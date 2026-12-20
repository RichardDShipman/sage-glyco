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
        let raw_feat = |p: &GlycanPSMRecord| -> [f64; 7] {
            [
                p.score,
                p.peptide_score,
                p.glycan_score,
                (-0.5 * (p.ppm_error / 2.5).powi(2)).exp(),
                p.delta_score,
                p.y_vote_count as f64,
                p.matched_fraction,
            ]
        };
        let n_all = psms.len() as f64;
        let mut g_sum = [0.0_f64; 7];
        for p in psms.iter() {
            let r = raw_feat(p);
            for i in 0..7 {
                g_sum[i] += r[i];
            }
        }
        let mut g_mean = [0.0_f64; 7];
        for i in 0..7 {
            g_mean[i] = g_sum[i] / n_all;
        }
        let mut g_var = [0.0_f64; 7];
        for p in psms.iter() {
            let r = raw_feat(p);
            for i in 0..7 {
                let d = r[i] - g_mean[i];
                g_var[i] += d * d;
            }
        }
        let mut g_std = [1.0_f64; 7];
        for i in 0..7 {
            g_std[i] = ((g_var[i] / n_all) + 1e-6).sqrt();
        }
        let feat = |p: &GlycanPSMRecord| -> [f64; 7] {
            let r = raw_feat(p);
            [
                (r[0] - g_mean[0]) / g_std[0],
                (r[1] - g_mean[1]) / g_std[1],
                (r[2] - g_mean[2]) / g_std[2],
                (r[3] - g_mean[3]) / g_std[3],
                (r[4] - g_mean[4]) / g_std[4],
                (r[5] - g_mean[5]) / g_std[5],
                (r[6] - g_mean[6]) / g_std[6],
            ]
        };
        // Use top-scoring targets (Percolator-style positive set) when n_t is large so noise targets don't dilute LDA
        let mut target_scores: Vec<f64> = psms.iter().filter(|p| !p.is_decoy).map(|p| p.score).collect();
        target_scores.sort_by(|a, b| b.total_cmp(a));
        let pos_cutoff = if target_scores.len() >= 80 {
            target_scores[target_scores.len() / 4]
        } else {
            f64::NEG_INFINITY
        };

        let mut sum_t = [0.0_f64; 7];
        let mut sum_d = [0.0_f64; 7];
        let mut n_t_pos = 0usize;
        for p in psms.iter() {
            let f = feat(p);
            if p.is_decoy {
                for i in 0..7 {
                    sum_d[i] += f[i];
                }
            } else if p.score >= pos_cutoff {
                n_t_pos += 1;
                for i in 0..7 {
                    sum_t[i] += f[i];
                }
            }
        }
        let n_t_eff = n_t_pos.max(1);
        let mut mu_t = [0.0_f64; 7];
        let mut mu_d = [0.0_f64; 7];
        for i in 0..7 {
            mu_t[i] = sum_t[i] / (n_t_eff as f64);
            mu_d[i] = sum_d[i] / (n_d as f64);
        }
        let mut var_t = [0.0_f64; 7];
        let mut var_d = [0.0_f64; 7];
        for p in psms.iter() {
            let f = feat(p);
            if p.is_decoy {
                for i in 0..7 {
                    let d = f[i] - mu_d[i];
                    var_d[i] += d * d;
                }
            } else if p.score >= pos_cutoff {
                for i in 0..7 {
                    let d = f[i] - mu_t[i];
                    var_t[i] += d * d;
                }
            }
        }
        let mut w = [0.0_f64; 7];
        let mut norm2 = 0.0_f64;
        for i in 0..7 {
            let vt = var_t[i] / (n_t_eff as f64);
            let vd = var_d[i] / (n_d as f64);
            let raw = ((mu_t[i] - mu_d[i]) / (vt + vd + 1.0)).max(0.0);
            w[i] = raw;
            norm2 += raw * raw;
        }
        let norm = norm2.sqrt();
        if norm > 1e-9 {
            report.lda_used = true;
            for i in 0..7 {
                w[i] /= norm;
            }
            let ds_alpha = if n_t_pos >= 80 { 0.40 } else { 0.70 };
            for p in psms.iter_mut() {
                let f = feat(p);
                let lda_z: f64 = (0..7).map(|i| w[i] * f[i]).sum();
                let ds = ds_alpha * f[0] + (1.0 - ds_alpha) * lda_z;
                p.discriminant_score = (ds * 100.0).round() / 100.0;
            }
            if std::env::var_os("SAGE_GLYCO_DEBUG_FDR").is_some() {
                eprintln!("DEBUG_FDR n_t={n_t} n_d={n_d} n_t_pos={n_t_pos} w={w:?}");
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
    if std::env::var_os("SAGE_GLYCO_DEBUG_FDR").is_some() {
        let mut shown = 0;
        for (rank, p) in psms.iter().enumerate() {
            if p.is_decoy {
                eprintln!(
                    "TOP_DECOY rank={rank} ds={:.2} score={:.1} pep={:.1} gly={:.1} ppm={:.2} dscore={:.1} mf={:.3} yv={} ox={} seq={} glycan={}",
                    p.discriminant_score, p.score, p.peptide_score, p.glycan_score, p.ppm_error, p.delta_score, p.matched_fraction, p.y_vote_count, p.oxonium_count, p.peptide, p.glycan_composition
                );
                shown += 1;
                if shown >= 15 {
                    break;
                }
            }
        }
    }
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
