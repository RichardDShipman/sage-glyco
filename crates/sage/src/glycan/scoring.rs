//! Peptide backbone `b`/`y`, `b/y+HexNAc`, Core-1 `b/y+HexHexNAc`, complementary pair,
//! and bounded hyperscore factorial scoring.

use super::{HEXNAC_MASS, HEX_MASS, RustGlycoSearchEngine};

/// Score peptide backbone `b`/`y` ions, HexNAc-retaining `b+HexNAc`/`y+HexNAc` ions (FR-GS-12),
/// and (when `include_hex_hexnac` is true for O-linked/Both) Core-1 `b+HexHexNAc`/`y+HexHexNAc` ions (FR-GS-14),
/// propagating variable M+15.994915 oxidation when present in `indexed_pep_mass` (FR-GS-19).
/// Returns `(backbone_score, matched_ion_count)`.
pub(crate) fn score_backbone_by_ions(
    seq: &str,
    peaks: &[(f64, f64)],
    frag_ppm: f64,
    base_intensity: f64,
    charge: u8,
    _is_decoy: bool,
    site_index: usize,
    include_hex_hexnac: bool,
    indexed_pep_mass: f64,
) -> (f64, usize) {
    let bytes = seq.as_bytes();
    let n = bytes.len();
    if n < 4 {
        return (0.0, 0);
    }
    let proton = 1.00727646677;
    let h2o = 18.010564684;
    let ox_m = RustGlycoSearchEngine::ox_met_shift_per_m(seq, indexed_pep_mass);
    let decoy_shift = 0.0;
    let mut score = 0.0;
    let mut matched = 0usize;
    let mut b_hits = vec![false; n];
    let mut y_hits = vec![false; n];

    // Prefix b-ions (b1 .. b_{n-1}) and b+HexNAc covering site_index
    let mut prefix_mass = decoy_shift;
    let mut b_run = 0usize;
    let mut max_b_run = 0usize;
    for (idx, &aa) in bytes[..n - 1].iter().enumerate() {
        prefix_mass +=
            RustGlycoSearchEngine::aa_residue_mass(aa) + if aa == b'M' { ox_m } else { 0.0 };
        let mut b_hit_here = false;
        if prefix_mass > 150.0 {
            let b_mz = prefix_mass + proton;
            let inten = RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, b_mz, frag_ppm);
            if inten > 0.0 {
                matched += 1;
                b_hit_here = true;
                score += 8.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
            }
            if charge >= 3 && prefix_mass > 320.0 {
                let b2_mz = (prefix_mass + 2.0 * proton) * 0.5;
                let inten2 =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, b2_mz, frag_ppm);
                if inten2 > 0.0 {
                    matched += 1;
                    b_hit_here = true;
                    score += 6.0 * (1.0 + (inten2 / base_intensity * 100.0).ln_1p());
                }
            }
        }
        if b_hit_here {
            b_hits[idx] = true;
            b_run += 1;
            max_b_run = max_b_run.max(b_run);
        } else {
            b_run = 0;
        }
        // Check b_i + HexNAc when fragment spans the glycosite (idx >= site_index)
        if idx >= site_index {
            let b_hexnac_mass = prefix_mass + HEXNAC_MASS;
            if b_hexnac_mass > 250.0 {
                let bh_mz = b_hexnac_mass + proton;
                let inten_h =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, bh_mz, frag_ppm);
                if inten_h > 0.0 {
                    matched += 1;
                    score += 11.0 * (1.0 + (inten_h / base_intensity * 100.0).ln_1p());
                }
            }
            if include_hex_hexnac {
                let b_core1_mz = prefix_mass + HEXNAC_MASS + HEX_MASS + proton;
                let inten_c1 =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, b_core1_mz, frag_ppm);
                if inten_c1 > 0.0 {
                    matched += 1;
                    score += 12.0 * (1.0 + (inten_c1 / base_intensity * 100.0).ln_1p());
                }
            }
        }
    }

    // Suffix y-ions (y1 .. y_{n-1}) and y+HexNAc covering site_index
    let mut suffix_mass = h2o + decoy_shift;
    let mut y_run = 0usize;
    let mut max_y_run = 0usize;
    for (rev_idx, &aa) in bytes[1..].iter().rev().enumerate() {
        let orig_idx = n - 1 - rev_idx;
        suffix_mass +=
            RustGlycoSearchEngine::aa_residue_mass(aa) + if aa == b'M' { ox_m } else { 0.0 };
        let mut y_hit_here = false;
        if suffix_mass > 170.0 {
            let y_mz = suffix_mass + proton;
            let inten = RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, y_mz, frag_ppm);
            if inten > 0.0 {
                matched += 1;
                y_hit_here = true;
                score += 9.5 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
            }
            if charge >= 3 && suffix_mass > 340.0 {
                let y2_mz = (suffix_mass + 2.0 * proton) * 0.5;
                let inten2 =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, y2_mz, frag_ppm);
                if inten2 > 0.0 {
                    matched += 1;
                    y_hit_here = true;
                    score += 7.0 * (1.0 + (inten2 / base_intensity * 100.0).ln_1p());
                }
            }
        }
        if y_hit_here {
            y_hits[orig_idx] = true;
            y_run += 1;
            max_y_run = max_y_run.max(y_run);
        } else {
            y_run = 0;
        }
        // Check y_j + HexNAc when suffix spans the glycosite (orig_idx <= site_index)
        if orig_idx <= site_index {
            let y_hexnac_mass = suffix_mass + HEXNAC_MASS;
            if y_hexnac_mass > 250.0 {
                let yh_mz = y_hexnac_mass + proton;
                let inten_h =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, yh_mz, frag_ppm);
                if inten_h > 0.0 {
                    matched += 1;
                    score += 12.0 * (1.0 + (inten_h / base_intensity * 100.0).ln_1p());
                }
            }
            if include_hex_hexnac {
                let y_core1_mz = suffix_mass + HEXNAC_MASS + HEX_MASS + proton;
                let inten_c1 =
                    RustGlycoSearchEngine::max_intensity_in_ppm_window(peaks, y_core1_mz, frag_ppm);
                if inten_c1 > 0.0 {
                    matched += 1;
                    score += 13.0 * (1.0 + (inten_c1 / base_intensity * 100.0).ln_1p());
                }
            }
        }
    }

    let longest_run = max_b_run.max(max_y_run);
    if longest_run >= 2 {
        score += 18.0 * (longest_run as f64);
    }
    let mut comp_pairs = 0usize;
    for i in 0..(n - 1) {
        if b_hits[i] && y_hits[i + 1] {
            comp_pairs += 1;
        }
    }
    if comp_pairs > 0 {
        score += 6.0 * (comp_pairs as f64);
    }
    // Sage-style bounded hyperscore factorial bonus for balanced b & y ladders
    let b_cnt = b_hits.iter().filter(|&&h| h).count().min(12);
    let y_cnt = y_hits.iter().filter(|&&h| h).count().min(12);
    let ln_fact = |k: usize| -> f64 { (2..=k).map(|x| (x as f64).ln()).sum() };
    score += 3.5 * (ln_fact(b_cnt) + ln_fact(y_cnt));
    (score, matched)
}
