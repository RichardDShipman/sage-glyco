//! Site-specific glycosite localization (O-Pair-style posterior probability & Level1-3),
//! fucosylation isomer assignment, and GlcNAc/GalNAc oxonium ratio classification.

use serde::{Deserialize, Serialize};

use super::{
    DissociationMode, GlycanComposition, GlycanMode, HEXNAC_MASS, RustGlycoSearchEngine,
};

/// Fucosylation positional isomer class (Arbor Finding 34).
#[derive(Copy, Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum FucosylationIsomer {
    /// Pure core alpha-1,6-fucose (FUT8) attached to reducing-terminal GlcNAc-1
    PureCore,
    /// Pure antenna/outer-arm fucose (Lewis-x/a/sLeX) yielding diagnostic m/z 512.197
    PureAntenna,
    /// Simultaneous core fucose (Y1+Fuc) and antenna fucose (m/z 512.197)
    Dual,
    /// Non-fucosylated or insufficient diagnostic fragment evidence
    Unassigned,
}

impl std::fmt::Display for FucosylationIsomer {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FucosylationIsomer::PureCore => write!(f, "CoreFucose"),
            FucosylationIsomer::PureAntenna => write!(f, "AntennaLewX"),
            FucosylationIsomer::Dual => write!(f, "DualFucose"),
            FucosylationIsomer::Unassigned => write!(f, "Unassigned"),
        }
    }
}

/// Assigns fucosylation isomer state based on Y1 vs Y1+Fuc fragmentation and
/// antenna oxonium ion m/z 512.197 (Arbor Finding 34).
pub fn assign_fucosylation_isomer(
    y1_intensity: f32,
    y1_fuc_intensity: f32,
    oxonium_512_intensity: f32,
) -> FucosylationIsomer {
    let has_core = (y1_fuc_intensity / y1_intensity.max(1.0)) >= 0.05;
    let has_antenna = oxonium_512_intensity > 0.0;

    match (has_core, has_antenna) {
        (true, false) => FucosylationIsomer::PureCore,
        (false, true) => FucosylationIsomer::PureAntenna,
        (true, true) => FucosylationIsomer::Dual,
        (false, false) => FucosylationIsomer::Unassigned,
    }
}

/// Enumerate all candidate glycosylation sites `(0-based index, residue char)` on `seq`.
pub fn find_all_glycosylation_sites(seq: &str, mode: GlycanMode) -> Vec<(usize, char)> {
    let bytes = seq.as_bytes();
    let mut sites = Vec::new();
    if mode != GlycanMode::OLinked && bytes.len() >= 3 {
        for i in 0..(bytes.len() - 2) {
            if bytes[i] == b'N'
                && bytes[i + 1] != b'P'
                && (bytes[i + 2] == b'S' || bytes[i + 2] == b'T' || bytes[i + 2] == b'C')
            {
                sites.push((i, 'N'));
            }
        }
    }
    if mode == GlycanMode::OLinked || (mode == GlycanMode::Both && sites.is_empty()) {
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'S' || b == b'T' {
                sites.push((i, b as char));
            }
        }
    }
    sites
}

/// Compute stereochemical GlcNAc vs GalNAc oxonium ratio (FR-GS-14):
/// `(I(138.0550) + I(168.0655)) / (I(126.0550) + I(144.0655) + 1.0)`.
/// Returns `(ratio, classification_label)`.
pub fn compute_oxonium_isomer_ratio(peaks: &[(f64, f64)], frag_ppm: f64) -> (f64, &'static str) {
    let i138 = RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, 138.0550, frag_ppm);
    let i168 = RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, 168.0655, frag_ppm);
    let i126 = RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, 126.0550, frag_ppm);
    let i144 = RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, 144.0655, frag_ppm);
    let total = i138 + i168 + i126 + i144;
    if total <= 0.0 {
        return (0.0, "Unassigned");
    }
    let ratio = (i138 + i168) / (i126 + i144 + 1.0);
    let label = if ratio >= 1.5 {
        "GlcNAc_Dominant"
    } else if ratio <= 0.8 {
        "GalNAc_Dominant"
    } else {
        "Mixed"
    };
    ((ratio * 1000.0).round() / 1000.0, label)
}

/// Compute site-specific localization score, posterior probability, and O-Pair-style Level (FR-GS-13).
/// Returns `(best_site_label, best_prob, level_str, best_site_index)`.
pub fn localize_glycosite(
    seq: &str,
    mode: GlycanMode,
    active_mode: DissociationMode,
    glycan: &GlycanComposition,
    peaks: &[(f64, f64)],
    frag_ppm: f64,
    base_intensity: f64,
    charge: u8,
    fallback_site: usize,
) -> (String, f64, String, usize) {
    let sites = find_all_glycosylation_sites(seq, mode);
    if sites.is_empty() {
        let bytes = seq.as_bytes();
        let ch = bytes.get(fallback_site).map(|&b| b as char).unwrap_or('N');
        return (
            format!("{}{}", ch, fallback_site + 1),
            1.0,
            "Level1".to_string(),
            fallback_site,
        );
    }
    if sites.len() == 1 {
        let (idx, ch) = sites[0];
        return (format!("{}{}", ch, idx + 1), 1.0, "Level1".to_string(), idx);
    }

    let bytes = seq.as_bytes();
    let n = bytes.len();
    let proton = 1.00727646677;
    let h2o = 18.010564684;

    // FR-GS-26: Pairwise (s_a, s_b) localization for di-O-glycopeptides (hexnac >= 2)
    if mode != GlycanMode::NLinked && glycan.hexnac >= 2 && sites.len() >= 2 {
        let mut pair_list: Vec<((usize, char), (usize, char))> = Vec::new();
        let mut pair_scores: Vec<(f64, usize)> = Vec::new();
        for a in 0..sites.len() {
            for b in (a + 1)..sites.len() {
                let (sa_idx, sa_ch) = sites[a];
                let (sb_idx, sb_ch) = sites[b];
                let mut p_score = 0.0_f64;
                let mut p_ions = 0usize;

                let mut prefix_mass = 0.0;
                for (idx, &aa) in bytes[..n.saturating_sub(1)].iter().enumerate() {
                    prefix_mass += RustGlycoSearchEngine::aa_residue_mass(aa);
                    let n_hexnac = if idx >= sb_idx {
                        2.0
                    } else if idx >= sa_idx {
                        1.0
                    } else {
                        0.0
                    };
                    if n_hexnac > 0.0 {
                        let bh_mz = prefix_mass + n_hexnac * HEXNAC_MASS + proton;
                        let inten = RustGlycoSearchEngine::max_intensity_in_ppm_window(
                            peaks, bh_mz, frag_ppm,
                        );
                        if inten > 0.0 {
                            p_ions += 1;
                            p_score += 9.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                        }
                    }
                }

                let mut suffix_mass = h2o;
                for (rev_idx, &aa) in bytes[1..].iter().rev().enumerate() {
                    let orig_idx = n - 1 - rev_idx;
                    suffix_mass += RustGlycoSearchEngine::aa_residue_mass(aa);
                    let n_hexnac = if orig_idx <= sa_idx {
                        2.0
                    } else if orig_idx <= sb_idx {
                        1.0
                    } else {
                        0.0
                    };
                    if n_hexnac > 0.0 {
                        let yh_mz = suffix_mass + n_hexnac * HEXNAC_MASS + proton;
                        let inten = RustGlycoSearchEngine::max_intensity_in_ppm_window(
                            peaks, yh_mz, frag_ppm,
                        );
                        if inten > 0.0 {
                            p_ions += 1;
                            p_score += 9.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                        }
                    }
                }

                pair_list.push(((sa_idx, sa_ch), (sb_idx, sb_ch)));
                pair_scores.push((p_score, p_ions));
            }
        }

        if !pair_list.is_empty() {
            let beta = 0.25_f64;
            let max_s = pair_scores
                .iter()
                .map(|x| x.0)
                .fold(f64::NEG_INFINITY, f64::max);
            let exps: Vec<f64> = pair_scores
                .iter()
                .map(|x| (beta * (x.0 - max_s)).exp())
                .collect();
            let sum_exp: f64 = exps.iter().sum::<f64>().max(1e-12);

            let mut best_k = 0usize;
            let mut best_prob = 0.0_f64;
            for (k, &e) in exps.iter().enumerate() {
                let p = e / sum_exp;
                if p > best_prob {
                    best_prob = p;
                    best_k = k;
                }
            }
            let ((sa_idx, sa_ch), (sb_idx, sb_ch)) = pair_list[best_k];
            let best_ions = pair_scores[best_k].1;
            let level = if best_prob >= 0.75 && best_ions >= 1 {
                "Level1"
            } else if best_prob >= 0.50 {
                "Level2"
            } else {
                "Level3"
            };
            return (
                format!("{}{},{}{}", sa_ch, sa_idx + 1, sb_ch, sb_idx + 1),
                (best_prob * 1000.0).round() / 1000.0,
                level.to_string(),
                sa_idx,
            );
        }
    }

    let is_etd_like = matches!(
        active_mode,
        DissociationMode::Ethcd | DissociationMode::Etd | DissociationMode::AiEtd
    );

    let mut site_scores: Vec<(f64, usize)> = Vec::with_capacity(sites.len());
    for &(s_idx, _) in &sites {
        let mut s_score = 0.0_f64;
        let mut s_ions = 0usize;

        if is_etd_like {
            let cz_frags = glycan.theoretical_cz_glyco_ions(seq, s_idx);
            for frag in &cz_frags {
                let inten =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, frag.mz, frag_ppm);
                if inten > 0.0 {
                    s_ions += 1;
                    s_score += 10.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                }
            }
        }

        // Score b+HexNAc / y+HexNAc site-retaining fragments
        let mut prefix_mass = 0.0;
        for (idx, &aa) in bytes[..n.saturating_sub(1)].iter().enumerate() {
            prefix_mass += RustGlycoSearchEngine::aa_residue_mass(aa);
            if idx >= s_idx {
                let bh_mz = prefix_mass + HEXNAC_MASS + proton;
                let inten =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, bh_mz, frag_ppm);
                if inten > 0.0 {
                    s_ions += 1;
                    s_score += 8.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                }
                if charge >= 3 {
                    let bh2_mz = (prefix_mass + HEXNAC_MASS + 2.0 * proton) * 0.5;
                    let inten2 =
                        RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, bh2_mz, frag_ppm);
                    if inten2 > 0.0 {
                        s_ions += 1;
                        s_score += 6.0 * (1.0 + (inten2 / base_intensity * 100.0).ln_1p());
                    }
                }
            }
        }

        let mut suffix_mass = h2o;
        for (rev_idx, &aa) in bytes[1..].iter().rev().enumerate() {
            let orig_idx = n - 1 - rev_idx;
            suffix_mass += RustGlycoSearchEngine::aa_residue_mass(aa);
            if orig_idx <= s_idx {
                let yh_mz = suffix_mass + HEXNAC_MASS + proton;
                let inten =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, yh_mz, frag_ppm);
                if inten > 0.0 {
                    s_ions += 1;
                    s_score += 8.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                }
                if charge >= 3 {
                    let yh2_mz = (suffix_mass + HEXNAC_MASS + 2.0 * proton) * 0.5;
                    let inten2 =
                        RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, yh2_mz, frag_ppm);
                    if inten2 > 0.0 {
                        s_ions += 1;
                        s_score += 6.0 * (1.0 + (inten2 / base_intensity * 100.0).ln_1p());
                    }
                }
            }
        }

        site_scores.push((s_score, s_ions));
    }

    // Softmax posterior probability with beta = 0.25
    let beta = 0.25_f64;
    let max_s = site_scores
        .iter()
        .map(|x| x.0)
        .fold(f64::NEG_INFINITY, f64::max);
    let exps: Vec<f64> = site_scores
        .iter()
        .map(|x| (beta * (x.0 - max_s)).exp())
        .collect();
    let sum_exp: f64 = exps.iter().sum::<f64>().max(1e-12);

    let mut best_k = 0usize;
    let mut best_prob = 0.0_f64;
    for (k, &e) in exps.iter().enumerate() {
        let p = e / sum_exp;
        if p > best_prob {
            best_prob = p;
            best_k = k;
        }
    }

    let (best_idx, best_ch) = sites[best_k];
    let best_ions = site_scores[best_k].1;
    let level = if best_prob >= 0.75 && best_ions >= 1 {
        "Level1"
    } else if best_prob >= 0.50 {
        "Level2"
    } else {
        "Level3"
    };

    (
        format!("{}{}", best_ch, best_idx + 1),
        (best_prob * 1000.0).round() / 1000.0,
        level.to_string(),
        best_idx,
    )
}
