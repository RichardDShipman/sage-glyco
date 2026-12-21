//! Workstream F: Two-pass open / wildcard glycan delta search (Pass 2 only).
//!
//! Runs exclusively on spectra left unidentified by Pass 1 that are oxonium-loud,
//! using Y0/Y1-anchored peptide lookup to discover recurrent glycan mass deltas
//! (e.g. +79.96 Da sulfate/phosphate, -291.10 Da sialic loss, +0.98 Da deamidation)
//! under its own separate FDR accounting (never pooled with Pass-1 q-values).

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use super::fdr::compute_q_values_with_audit;
use super::{
    calculate_ccs, localization, FucosylationIsomer, GlycanPSMRecord, RustGlycoSearchEngine,
    DIAGNOSTIC_OXONIUM_IONS_18PLEX, HEXNAC_MASS,
};

const PROTON_MASS: f64 = 1.00727646677;
pub const DEFAULT_OPEN_DELTA_WINDOW_DA: f64 = 300.0;

/// Summary of recurrent Pass-2 delta masses for `run_metadata.json`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct OpenDeltaReport {
    pub pass2_candidates: usize,
    pub pass2_1pct_fdr: usize,
    pub delta_histogram_1da: BTreeMap<i64, usize>,
    pub named_recurrent_deltas: BTreeMap<String, usize>,
}

/// Annotate known biochemical delta masses within `±0.05 Da`.
pub fn classify_known_delta(delta_da: f64) -> Option<&'static str> {
    let candidates = [
        (79.956815, "sulfate (+79.9568 Da)"),
        (79.966331, "phosphate (+79.9663 Da)"),
        (-291.095417, "neuac_loss (-291.0954 Da)"),
        (0.984016, "deamidation (+0.9840 Da)"),
        (15.994915, "oxidation (+15.9949 Da)"),
        (146.057909, "fucose (+146.0579 Da)"),
        (162.052824, "hexose (+162.0528 Da)"),
        (203.079373, "hexnac (+203.0794 Da)"),
    ];
    for &(mass, label) in &candidates {
        if (delta_da - mass).abs() <= 0.05 {
            return Some(label);
        }
    }
    None
}

/// Run Pass-2 open-delta search on a single spectrum that Pass 1 left unidentified.
#[allow(clippy::too_many_arguments)]
pub fn search_spectrum_open_pass2(
    engine: &RustGlycoSearchEngine,
    peaks: &[(f64, f64)],
    base_intensity: f64,
    prec_mz: f64,
    charge: u8,
    inverse_k0_opt: Option<f64>,
    ms1_intensity: f64,
    scan_id: &str,
    filename: &str,
    rt_min: f32,
    window_da: f64,
) -> Option<GlycanPSMRecord> {
    if peaks.is_empty() || base_intensity <= 0.0 || engine.glycans.is_empty() {
        return None;
    }
    let frag_ppm = engine.params.fragment_tol_ppm;
    let ox_count = DIAGNOSTIC_OXONIUM_IONS_18PLEX
        .iter()
        .filter(|&&ox| {
            let inten = RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, ox, frag_ppm);
            (inten / base_intensity) >= engine.params.min_oxonium_intensity
        })
        .count();
    if ox_count < 2 {
        return None;
    }
    let neutral_mass = (prec_mz - PROTON_MASS) * (charge as f64);
    if neutral_mass < 900.0 || neutral_mass > 7500.0 {
        return None;
    }
    let tol_da = (neutral_mass * engine.params.precursor_tol_ppm * 1e-6).max(0.02);
    let inv_k0 = inverse_k0_opt.unwrap_or(0.0);
    let ccs = if inv_k0 > 0.0 {
        calculate_ccs(inv_k0, charge, neutral_mass)
    } else {
        0.0
    };
    let (oxonium_isomer_ratio, hexnac_isomer_lbl) =
        localization::compute_oxonium_isomer_ratio(peaks, frag_ppm);
    let ox512_int =
        RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, 512.1974, frag_ppm) as f32;

    // Take top-15 intense peaks above 400 m/z as candidate Y0 / Y1 anchors
    let mut top_peaks: Vec<(f64, f64)> = peaks
        .iter()
        .copied()
        .filter(|&(mz, inten)| mz >= 400.0 && inten > 0.0)
        .collect();
    top_peaks.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.total_cmp(&b.0)));
    top_peaks.truncate(15);

    let mut best: Option<GlycanPSMRecord> = None;
    let mut best_score = f64::NEG_INFINITY;
    let mut second_best_score = f64::NEG_INFINITY;

    for &(mz, anchor_inten) in &top_peaks {
        for yc in 1..=charge.min(2) {
            let y_neutral = (mz - PROTON_MASS) * (yc as f64);
            for &pep_offset in &[0.0, HEXNAC_MASS] {
                let est_pep = y_neutral - pep_offset;
                if est_pep < 500.0 || est_pep > 5000.0 {
                    continue;
                }
                let lo = engine
                    .peptides
                    .partition_point(|p| p.mass < est_pep - tol_da);
                for pep in &engine.peptides[lo..] {
                    if pep.mass > est_pep + tol_da {
                        break;
                    }
                    let obs_glycan_mass = neutral_mass - pep.mass;
                    if obs_glycan_mass < 200.0 {
                        continue;
                    }
                    // Nearest library glycan via binary search
                    let g_idx = engine
                        .glycans
                        .partition_point(|g| g.1 < obs_glycan_mass);
                    let mut nearest_idx = None;
                    let mut min_abs_delta = f64::INFINITY;
                    for cand in [g_idx.saturating_sub(1), g_idx] {
                        if let Some(g) = engine.glycans.get(cand) {
                            let d = (obs_glycan_mass - g.1).abs();
                            if d < min_abs_delta {
                                min_abs_delta = d;
                                nearest_idx = Some(cand);
                            }
                        }
                    }
                    let Some(gi) = nearest_idx else { continue };
                    if min_abs_delta > window_da {
                        continue;
                    }
                    let (g_comp, g_mass, g_str, g_class, _g_role) = &engine.glycans[gi];
                    let delta_da = obs_glycan_mass - *g_mass;

                    // Score peptide b/y backbone using existing engine scorer
                    let (pep_score, matched_by) = RustGlycoSearchEngine::score_backbone_by_ions(
                        &pep.sequence,
                        peaks,
                        frag_ppm,
                        base_intensity,
                        charge,
                        pep.decoy,
                        pep.site_index,
                        false,
                        pep.mass,
                    );
                    if pep_score < engine.params.min_fragment_score {
                        continue;
                    }
                    let total_score = pep_score + (ox_count as f64) * 2.5;
                    if total_score < engine.params.min_total_score {
                        continue;
                    }
                    if total_score <= best_score {
                        if total_score > second_best_score {
                            second_best_score = total_score;
                        }
                        continue;
                    }
                    if best.is_some() && best_score > second_best_score {
                        second_best_score = best_score;
                    }
                    best_score = total_score;

                    // Anchor mass accuracy (ppm) of the matched Y0/Y1 ion against pep.mass
                    let anchor_ppm = ((est_pep - pep.mass) / pep.mass.max(1.0)) * 1e6;
                    let n_theo_by = ((pep.sequence.len().saturating_sub(1)) * 2).max(1) as f64;
                    let by_frac = ((matched_by as f64) / n_theo_by).min(1.0);
                    let y_inten_frac = (anchor_inten / base_intensity).min(1.0);

                    let fucosylation_isomer = if g_comp.dhex > 0 {
                        let y1_mz = (pep.mass + HEXNAC_MASS) / (yc as f64) + PROTON_MASS;
                        let y1_fuc_mz =
                            (pep.mass + HEXNAC_MASS + 146.057909) / (yc as f64) + PROTON_MASS;
                        let y1_int = RustGlycoSearchEngine::max_intensity_in_ppm_window(
                            peaks, y1_mz, frag_ppm,
                        ) as f32;
                        let y1_fuc_int = RustGlycoSearchEngine::max_intensity_in_ppm_window(
                            peaks, y1_fuc_mz, frag_ppm,
                        ) as f32;
                        match localization::assign_fucosylation_isomer(
                            y1_int, y1_fuc_int, ox512_int,
                        ) {
                            FucosylationIsomer::PureCore => "CoreFucose",
                            FucosylationIsomer::PureAntenna => "AntennaLewX",
                            FucosylationIsomer::Dual => "DualFucose",
                            FucosylationIsomer::Unassigned => "Unassigned",
                        }
                    } else {
                        "NonFucosylated"
                    };

                    let sites =
                        localization::find_all_glycosylation_sites(&pep.sequence, engine.params.mode);
                    let (loc_prob, loc_level) = if sites.len() == 1 {
                        (1.0, "Level1")
                    } else {
                        (0.0, "Unlocalized")
                    };

                    best = Some(GlycanPSMRecord {
                        scan: scan_id.to_string(),
                        file: filename.to_string(),
                        rt_min,
                        precursor_mz: (prec_mz * 1e5).round() / 1e5,
                        charge,
                        neutral_mass: (neutral_mass * 1e4).round() / 1e4,
                        inverse_k0: (inv_k0 * 1e4).round() / 1e4,
                        ccs_angstrom2: (ccs * 100.0).round() / 100.0,
                        peptide: pep.sequence.clone(),
                        proteins: pep.proteins.clone(),
                        glycan_composition: format!("{g_str}[{delta_da:+.4}]"),
                        glycan_class: (*g_class).to_string(),
                        glycan_role: "target".to_string(),
                        glycan_mass: (*g_mass * 1e4).round() / 1e4,
                        pep_mass: (pep.mass * 1e4).round() / 1e4,
                        delta_mass_da: (delta_da * 1e5).round() / 1e5,
                        ppm_error: (anchor_ppm * 100.0).round() / 100.0,
                        oxonium_count: ox_count,
                        peptide_score: (pep_score * 100.0).round() / 100.0,
                        glycan_score: (ox_count as f64) * 2.5,
                        decoy_glycan_score: 0.0,
                        frag_score: (pep_score * 100.0).round() / 100.0,
                        score: (total_score * 100.0).round() / 100.0,
                        delta_score: 0.0,
                        discriminant_score: (total_score * 100.0).round() / 100.0,
                        dissociation_mode: "open_pass2".to_string(),
                        fucosylation_isomer: fucosylation_isomer.to_string(),
                        oxonium_isomer_ratio: (oxonium_isomer_ratio * 1000.0).round() / 1000.0,
                        hexnac_isomer: hexnac_isomer_lbl.to_string(),
                        glycosite_pos: format!("N{}", pep.site_index + 1),
                        localization_prob: loc_prob,
                        localization_level: loc_level.to_string(),
                        ms1_intensity: (ms1_intensity * 10.0).round() / 10.0,
                        is_decoy: pep.decoy,
                        q_value: 1.0,
                        glycan_q_value: 1.0,
                        y_vote_count: 1,
                        y_vote_intensity_fraction: (y_inten_frac * 1000.0).round() / 1000.0,
                        monoisotope_offset: 0,
                        fragment_tol_used: format!("{frag_ppm:.1}ppm"),
                        sialic_loss_count: 0,
                        hypothesis_class: "open".to_string(),
                        matched_fraction: (by_frac * 1000.0).round() / 1000.0,
                        by_matched_fraction: (by_frac * 1000.0).round() / 1000.0,
                        cz_matched_fraction: 0.0,
                        glytoucan_accession: String::new(),
                    });
                }
            }
        }
    }
    if let Some(ref mut psm) = best {
        if second_best_score > 0.0 && best_score > second_best_score {
            psm.delta_score = ((best_score - second_best_score) * 100.0).round() / 100.0;
        }
    }
    best
}

/// Compute independent Pass-2 FDR (never pooled with Pass-1) and emit delta histogram.
pub fn compute_open_q_values(open_psms: &mut [GlycanPSMRecord]) -> OpenDeltaReport {
    let audit = compute_q_values_with_audit(open_psms);
    let mut rep = OpenDeltaReport {
        pass2_candidates: open_psms.len(),
        pass2_1pct_fdr: audit.pass_joint_1pct,
        ..Default::default()
    };
    for p in open_psms.iter() {
        if !p.is_decoy && p.q_value <= 0.01 {
            let bin = p.delta_mass_da.round() as i64;
            *rep.delta_histogram_1da.entry(bin).or_insert(0) += 1;
            if let Some(lbl) = classify_known_delta(p.delta_mass_da) {
                *rep.named_recurrent_deltas.entry(lbl.to_string()).or_insert(0) += 1;
            }
        }
    }
    rep
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_classify_known_delta() {
        assert_eq!(classify_known_delta(79.957), Some("sulfate (+79.9568 Da)"));
        assert_eq!(classify_known_delta(-291.095), Some("neuac_loss (-291.0954 Da)"));
        assert_eq!(classify_known_delta(12.345), None);
    }
}
