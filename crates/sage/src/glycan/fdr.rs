//! Workstream H: Error control — L2-regularized 6-feature LDA, 2D peptide+glycan FDR,
//! separate hypothesis-class accounting, and split N/O + regime localization FLR summary.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::GlycanPSMRecord;

/// Summary of FDR, entrapment, hypothesis-class mixture, and localization FLR for MIRAGE `run_metadata.json`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct FdrAuditReport {
    pub lda_used: bool,
    pub lda_features: Vec<String>,
    pub n_targets: usize,
    pub n_decoys: usize,
    pub pass_joint_1pct: usize,
    pub q0_target_fraction: f64,
    pub neugc_entrapment_count: usize,
    pub neugc_entrapment_rate: f64,
    pub hypothesis_class_counts: BTreeMap<String, usize>,
    pub localization_level_counts: BTreeMap<String, usize>,
}

/// Perform L2-regularized 6-feature Fisher LDA and 2D (peptide + glycan) target-decoy q-value estimation.
pub fn compute_q_values_with_audit(psms: &mut [GlycanPSMRecord]) -> FdrAuditReport {
    let mut report = FdrAuditReport {
        lda_features: vec![
            "score".to_string(),
            "peptide_score".to_string(),
            "glycan_score".to_string(),
            "ppm_gaussian_4ppm".to_string(),
            "delta_score".to_string(),
            "y_vote_count".to_string(),
            "matched_fraction".to_string(),
            "by_matched_fraction".to_string(),
            "cz_matched_fraction".to_string(),
        ],
        ..Default::default()
    };
    if psms.is_empty() {
        return report;
    }

    let n_t = psms.iter().filter(|p| !p.is_decoy).count();
    let n_d = psms.iter().filter(|p| p.is_decoy).count();
    report.n_targets = n_t;
    report.n_decoys = n_d;

    if n_t >= 10 && n_d >= 5 {
        // Estimate run-level mass calibration offset & empirical ppm spread from top 10% targets
        let (ppm_offset, ppm_sigma) = {
            let mut top_targets: Vec<(f64, f64)> = psms
                .iter()
                .filter(|p| !p.is_decoy)
                .map(|p| (p.score, p.ppm_error))
                .collect();
            top_targets.sort_by(|a, b| b.0.total_cmp(&a.0));
            let k = (top_targets.len() / 10).max(10).min(top_targets.len());
            let mut ppms: Vec<f64> = top_targets[..k].iter().map(|x| x.1).collect();
            ppms.sort_by(|a, b| a.total_cmp(b));
            let med = ppms[ppms.len() / 2];
            let ppm_offset = if med.abs() >= 1.5 { med.clamp(-5.0, 5.0) } else { 0.0 };
            let mut devs: Vec<f64> = ppms.iter().map(|&x| (x - ppm_offset).abs()).collect();
            devs.sort_by(|a, b| a.total_cmp(b));
            let sigma = (devs[devs.len() / 2] * 1.4826).clamp(2.5, 6.0);
            (ppm_offset, sigma)
        };
        let raw_feat = |p: &GlycanPSMRecord| -> [f64; 9] {
            [
                p.score,
                p.peptide_score,
                p.glycan_score,
                (-0.5 * ((p.ppm_error - ppm_offset) / ppm_sigma).powi(2)).exp(),
                p.delta_score,
                p.y_vote_count as f64,
                p.matched_fraction,
                p.by_matched_fraction,
                p.cz_matched_fraction,
            ]
        };
        let n_all = psms.len() as f64;
        let mut g_sum = [0.0_f64; 9];
        for p in psms.iter() {
            let r = raw_feat(p);
            for i in 0..9 {
                g_sum[i] += r[i];
            }
        }
        let mut g_mean = [0.0_f64; 9];
        for i in 0..9 {
            g_mean[i] = g_sum[i] / n_all;
        }
        let mut g_var = [0.0_f64; 9];
        for p in psms.iter() {
            let r = raw_feat(p);
            for i in 0..9 {
                let d = r[i] - g_mean[i];
                g_var[i] += d * d;
            }
        }
        let mut g_std = [1.0_f64; 9];
        for i in 0..9 {
            g_std[i] = ((g_var[i] / n_all) + 1e-6).sqrt();
        }
        let feat = |p: &GlycanPSMRecord| -> [f64; 9] {
            let r = raw_feat(p);
            [
                (r[0] - g_mean[0]) / g_std[0],
                (r[1] - g_mean[1]) / g_std[1],
                (r[2] - g_mean[2]) / g_std[2],
                (r[3] - g_mean[3]) / g_std[3],
                (r[4] - g_mean[4]) / g_std[4],
                (r[5] - g_mean[5]) / g_std[5],
                (r[6] - g_mean[6]) / g_std[6],
                (r[7] - g_mean[7]) / g_std[7],
                (r[8] - g_mean[8]) / g_std[8],
            ]
        };
        // Two-pass Percolator-style positive set: targets above 98th-pct decoy (capped at top 12.5%)
        let mut target_scores: Vec<f64> = psms.iter().filter(|p| !p.is_decoy).map(|p| p.score).collect();
        target_scores.sort_by(|a, b| b.total_cmp(a));
        let mut decoy_scores: Vec<f64> = psms.iter().filter(|p| p.is_decoy).map(|p| p.score).collect();
        decoy_scores.sort_by(|a, b| b.total_cmp(a));
        let decoy_p98 = if decoy_scores.len() >= 20 {
            decoy_scores[(decoy_scores.len() / 50).min(decoy_scores.len() - 1)]
        } else {
            f64::NEG_INFINITY
        };
        let pos_cutoff = if target_scores.len() >= 80 {
            let pct_cut = target_scores[(target_scores.len() / 8).max(15).min(target_scores.len() - 1)];
            let floor_cut = target_scores[19.min(target_scores.len() - 1)];
            pct_cut.max(decoy_p98).min(floor_cut)
        } else {
            f64::NEG_INFINITY
        };

        let fit_lda = |items: &[GlycanPSMRecord], is_pos: &dyn Fn(&GlycanPSMRecord) -> bool| -> Option<[f64; 9]> {
            let mut sum_t = [0.0_f64; 9];
            let mut sum_d = [0.0_f64; 9];
            let mut n_t_pos = 0usize;
            for p in items.iter() {
                let f = feat(p);
                if p.is_decoy {
                    for i in 0..9 {
                        sum_d[i] += f[i];
                    }
                } else if is_pos(p) {
                    n_t_pos += 1;
                    for i in 0..9 {
                        sum_t[i] += f[i];
                    }
                }
            }
            if n_t_pos < 5 {
                return None;
            }
            let n_t_eff = n_t_pos.max(1);
            let mut mu_t = [0.0_f64; 9];
            let mut mu_d = [0.0_f64; 9];
            for i in 0..9 {
                mu_t[i] = sum_t[i] / (n_t_eff as f64);
                mu_d[i] = sum_d[i] / (n_d as f64);
            }
            let mut var_t = [0.0_f64; 9];
            let mut var_d = [0.0_f64; 9];
            for p in items.iter() {
                let f = feat(p);
                if p.is_decoy {
                    for i in 0..9 {
                        let d = f[i] - mu_d[i];
                        var_d[i] += d * d;
                    }
                } else if is_pos(p) {
                    for i in 0..9 {
                        let d = f[i] - mu_t[i];
                        var_t[i] += d * d;
                    }
                }
            }
            let mut w = [0.0_f64; 9];
            let mut norm2 = 0.0_f64;
            for i in 0..9 {
                let vt = var_t[i] / (n_t_eff as f64);
                let vd = var_d[i] / (n_d as f64);
                let raw = ((mu_t[i] - mu_d[i]) / (vt + vd + 1.0)).max(0.0);
                w[i] = raw;
                norm2 += raw * raw;
            }
            let norm = norm2.sqrt();
            if norm > 1e-9 {
                for i in 0..9 {
                    w[i] /= norm;
                }
                Some(w)
            } else {
                None
            }
        };

        let n_t_pos_init = psms.iter().filter(|p| !p.is_decoy && p.score >= pos_cutoff).count();
        if let Some(mut w) = fit_lda(psms, &|p| p.score >= pos_cutoff) {
            report.lda_used = true;
            let ds_alpha = if n_t_pos_init >= 60 { 0.25 } else { 0.70 };
            for p in psms.iter_mut() {
                let f = feat(p);
                let lda_z: f64 = (0..9).map(|i| w[i] * f[i]).sum();
                let ds = ds_alpha * f[0] + (1.0 - ds_alpha) * lda_z;
                p.discriminant_score = (ds * 100.0).round() / 100.0;
            }
            // Pass 2 refinement on preliminary q <= 0.05 targets when sufficient positives exist
            if n_t >= 40 && n_d >= 10 {
                let mut order: Vec<usize> = (0..psms.len()).collect();
                order.sort_by(|&a, &b| psms[b].discriminant_score.total_cmp(&psms[a].discriminant_score));
                let mut t_cnt = 0usize;
                let mut d_cnt = 0usize;
                let mut pass1_q = vec![1.0_f64; psms.len()];
                for &idx in &order {
                    if psms[idx].is_decoy {
                        d_cnt += 1;
                    } else {
                        t_cnt += 1;
                    }
                    pass1_q[idx] = if t_cnt > 0 { ((d_cnt as f64) / (t_cnt as f64)).min(1.0) } else { 1.0 };
                }
                let mut min_q = 1.0_f64;
                for &idx in order.iter().rev() {
                    if pass1_q[idx] < min_q {
                        min_q = pass1_q[idx];
                    } else {
                        pass1_q[idx] = min_q;
                    }
                }
                let mut pos_ids: std::collections::HashSet<String> = std::collections::HashSet::new();
                for (idx, p) in psms.iter().enumerate() {
                    if !p.is_decoy && pass1_q[idx] <= 0.05 {
                        pos_ids.insert(p.scan.clone());
                    }
                }
                if pos_ids.len() >= 15 {
                    if let Some(w2) = fit_lda(psms, &|p| pos_ids.contains(&p.scan)) {
                        w = w2;
                        let ds_alpha2 = if pos_ids.len() >= 30 { 0.20 } else { 0.60 };
                        for p in psms.iter_mut() {
                            let f = feat(p);
                            let lda_z: f64 = (0..9).map(|i| w[i] * f[i]).sum();
                            let ds = ds_alpha2 * f[0] + (1.0 - ds_alpha2) * lda_z;
                            p.discriminant_score = (ds * 100.0).round() / 100.0;
                        }
                    }
                }
            }
        } else {
            for p in psms.iter_mut() {
                p.discriminant_score = ((0.85 * p.score
                    + 0.15 * p.delta_score
                    + 10.0 * (-0.5 * (p.ppm_error / 4.0).powi(2)).exp())
                    * 100.0)
                    .round()
                    / 100.0;
            }
        }
    } else {
        for p in psms.iter_mut() {
            p.discriminant_score = ((0.85 * p.score
                + 0.15 * p.delta_score
                + 10.0 * (-0.5 * (p.ppm_error / 4.0).powi(2)).exp())
                * 100.0)
                .round()
                / 100.0;
        }
    }

    // Primary Target-Decoy q-value ranked by `discriminant_score`
    psms.sort_by(|a, b| b.discriminant_score.total_cmp(&a.discriminant_score));
    let mut targets = 0usize;
    let mut decoys = 0usize;
    for psm in psms.iter_mut() {
        if psm.is_decoy {
            decoys += 1;
        } else {
            targets += 1;
        }
        let fdr = if targets > 0 {
            (decoys as f64) / (targets as f64)
        } else {
            1.0
        };
        psm.q_value = fdr.min(1.0);
    }
    let mut min_q = 1.0_f64;
    for psm in psms.iter_mut().rev() {
        if psm.q_value < min_q {
            min_q = psm.q_value;
        } else {
            psm.q_value = min_q;
        }
        psm.q_value = (psm.q_value * 100000.0).round() / 100000.0;
    }

    // Empirical 2D Glycan-Axis FDR using paired random-shift glycan decoys (FR-GS-23/28)
    let mut target_glycan_scores: Vec<f64> = psms
        .iter()
        .filter(|p| !p.is_decoy)
        .map(|p| p.glycan_score)
        .collect();
    let mut decoy_glycan_scores: Vec<f64> = psms
        .iter()
        .filter(|p| !p.is_decoy)
        .map(|p| p.decoy_glycan_score)
        .collect();
    target_glycan_scores.sort_by(|a, b| a.total_cmp(b));
    decoy_glycan_scores.sort_by(|a, b| a.total_cmp(b));

    if !decoy_glycan_scores.is_empty() && !target_glycan_scores.is_empty() {
        for psm in psms.iter_mut() {
            let d_above = decoy_glycan_scores.len()
                - decoy_glycan_scores.partition_point(|&s| s < psm.glycan_score);
            let t_above = (target_glycan_scores.len()
                - target_glycan_scores.partition_point(|&s| s < psm.glycan_score))
            .max(1);
            let gfdr = ((d_above as f64) / (t_above as f64)).min(1.0);
            psm.glycan_q_value = (gfdr * 1e5).round() / 1e5;
        }
        let mut order: Vec<usize> = (0..psms.len()).collect();
        order.sort_by(|&a, &b| psms[b].glycan_score.total_cmp(&psms[a].glycan_score));
        let mut min_gq = 1.0_f64;
        for &idx in order.iter().rev() {
            if psms[idx].glycan_q_value < min_gq {
                min_gq = psms[idx].glycan_q_value;
            } else {
                psms[idx].glycan_q_value = min_gq;
            }
        }
    }

    // Populate audit metrics at joint 1% FDR
    let mut q0_count = 0usize;
    for p in psms.iter() {
        if !p.is_decoy && p.q_value <= 0.01 && p.glycan_q_value <= 0.01 {
            report.pass_joint_1pct += 1;
            if p.q_value == 0.0 && p.glycan_q_value == 0.0 {
                q0_count += 1;
            }
            if p.glycan_role == "entrapment" {
                report.neugc_entrapment_count += 1;
            }
            *report
                .hypothesis_class_counts
                .entry(p.hypothesis_class.clone())
                .or_insert(0) += 1;
            *report
                .localization_level_counts
                .entry(p.localization_level.clone())
                .or_insert(0) += 1;
        }
    }
    if report.pass_joint_1pct > 0 {
        report.q0_target_fraction =
            (q0_count as f64) / (report.pass_joint_1pct as f64);
        report.neugc_entrapment_rate =
            (report.neugc_entrapment_count as f64) / (report.pass_joint_1pct as f64);
    }
    report
}
