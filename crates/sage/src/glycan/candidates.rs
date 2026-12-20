//! Workstream B: Y-complementary glycan-first candidate pre-filtering (`YComplementaryIndex`).
//!
//! Inspired by pGlyco glycan-first indexing (Zeng et al. 2016, DOI 10.1038/srep25102;
//! Liu et al. 2017, DOI 10.1038/s41467-017-00535-2; Zeng et al. 2021, DOI 10.1038/s41592-021-01306-0),
//! implemented clean-room in Rust inside the `glycan` containment boundary.

use std::collections::HashMap;

use super::{DHEX_MASS, GlycanComposition, GlycanRole, HEXNAC_MASS, HEX_MASS, NEUAC_MASS};

const BIN_WIDTH_DA: f64 = 0.1;
const PROTON_MASS: f64 = 1.00727646677;
const TOP_PEAKS_FOR_VOTE: usize = 50;

/// Per-glycan vote tally produced by `YComplementaryIndex::vote_spectrum`.
#[derive(Copy, Clone, Debug, Default, PartialEq)]
pub struct YVote {
    pub votes: u16,
    pub intensity_fraction: f64,
}

#[derive(Copy, Clone, Debug)]
struct IndexBucketEntry {
    glycan_idx: usize,
    remainder_mass: f64,
}

/// Inverted index mapping glycan remainder masses (`precursor_neutral - Y_neutral`) to library indices.
#[derive(Clone, Debug, Default)]
pub struct YComplementaryIndex {
    bins: HashMap<i64, Vec<IndexBucketEntry>>,
    num_glycans: usize,
}

impl YComplementaryIndex {
    /// Build a `YComplementaryIndex` from the sorted glycan library.
    pub fn build(glycans: &[(GlycanComposition, f64, String, &'static str, GlycanRole)]) -> Self {
        let mut bins: HashMap<i64, Vec<IndexBucketEntry>> = HashMap::new();
        for (idx, (comp, glycan_mass, _, _, _)) in glycans.iter().enumerate() {
            let mut remainders = Vec::with_capacity(6);
            // Y0 remainder: precursor - Y0 = glycan_mass
            remainders.push(*glycan_mass);
            // Y1 remainder: precursor - Y1 = glycan_mass - HexNAc
            if comp.hexnac >= 1 {
                remainders.push(*glycan_mass - HEXNAC_MASS);
            }
            // Y1+Fuc remainder
            if comp.hexnac >= 1 && comp.dhex >= 1 {
                remainders.push(*glycan_mass - HEXNAC_MASS - DHEX_MASS);
            }
            // Y2 remainder: glycan_mass - 2*HexNAc
            if comp.hexnac >= 2 {
                remainders.push(*glycan_mass - 2.0 * HEXNAC_MASS);
            }
            // Y3 remainder: glycan_mass - 2*HexNAc - Hex
            if comp.hexnac >= 2 && comp.hex >= 1 {
                remainders.push(*glycan_mass - 2.0 * HEXNAC_MASS - HEX_MASS);
            }
            // Desialylated precursor/remainder (-1 NeuAc)
            if comp.neuac >= 1 {
                remainders.push(*glycan_mass - NEUAC_MASS);
            }

            for rem in remainders {
                if rem >= 0.0 {
                    let bin = (rem / BIN_WIDTH_DA).round() as i64;
                    bins.entry(bin).or_default().push(IndexBucketEntry {
                        glycan_idx: idx,
                        remainder_mass: rem,
                    });
                }
            }
        }
        Self {
            bins,
            num_glycans: glycans.len(),
        }
    }

    /// Vote for library glycan compositions using the top-N intense peaks above 250 m/z.
    ///
    /// Deterministic: peak selection breaks intensity ties by ascending m/z, and each peak
    /// votes at most once per `glycan_idx`.
    pub fn vote_spectrum(
        &self,
        neutral_mass: f64,
        peaks: &[(f64, f64)],
        base_intensity: f64,
        charge: u8,
        tol_da: f64,
    ) -> Vec<YVote> {
        let mut votes = vec![YVote::default(); self.num_glycans];
        if self.num_glycans == 0 || peaks.is_empty() || base_intensity <= 0.0 {
            return votes;
        }

        let mut candidate_peaks: Vec<(f64, f64)> = peaks
            .iter()
            .copied()
            .filter(|&(mz, inten)| mz >= 250.0 && inten > 0.0)
            .collect();
        candidate_peaks.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.total_cmp(&b.0)));
        let max_peaks = if tol_da >= 0.2 { 80 } else { TOP_PEAKS_FOR_VOTE };
        candidate_peaks.truncate(max_peaks);

        let max_yc = charge.clamp(1, 3);
        let bin_radius = ((tol_da / BIN_WIDTH_DA).ceil() as i64).max(1);
        let mut seen_for_peak = vec![usize::MAX; self.num_glycans];

        for (peak_ord, &(mz, inten)) in candidate_peaks.iter().enumerate() {
            let rel_int = inten / base_intensity;
            for yc in 1..=max_yc {
                let peak_neutral = (mz - PROTON_MASS) * (yc as f64);
                let remainder = neutral_mass - peak_neutral;
                if remainder < -tol_da {
                    continue;
                }
                let center_bin = (remainder / BIN_WIDTH_DA).round() as i64;
                for b in (center_bin - bin_radius)..=(center_bin + bin_radius) {
                    if let Some(entries) = self.bins.get(&b) {
                        for entry in entries {
                            if (entry.remainder_mass - remainder).abs() <= tol_da
                                && seen_for_peak[entry.glycan_idx] != peak_ord
                            {
                                seen_for_peak[entry.glycan_idx] = peak_ord;
                                votes[entry.glycan_idx].votes =
                                    votes[entry.glycan_idx].votes.saturating_add(1);
                                votes[entry.glycan_idx].intensity_fraction += rel_int;
                            }
                        }
                    }
                }
            }
        }
        votes
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_y_complementary_index_votes_true_glycan() {
        let g1 = GlycanComposition::new(5, 2, 0, 0);
        let g2 = GlycanComposition::new(6, 5, 1, 2);
        let glycans = vec![
            (g1, g1.monoisotopic_mass(), g1.to_verbose_string(), g1.classify_class(), GlycanRole::Target),
            (g2, g2.monoisotopic_mass(), g2.to_verbose_string(), g2.classify_class(), GlycanRole::Target),
        ];
        let index = YComplementaryIndex::build(&glycans);
        let pep_mass = 1200.0;
        let neutral_mass = pep_mass + g1.monoisotopic_mass();
        let y0_mz = (pep_mass + 2.0 * PROTON_MASS) / 2.0;
        let y1_mz = (pep_mass + HEXNAC_MASS + 2.0 * PROTON_MASS) / 2.0;
        let y2_mz = (pep_mass + 2.0 * HEXNAC_MASS + 2.0 * PROTON_MASS) / 2.0;
        let peaks = vec![(y0_mz, 500.0), (y1_mz, 1000.0), (y2_mz, 400.0)];

        let votes = index.vote_spectrum(neutral_mass, &peaks, 1000.0, 3, 0.05);
        assert!(votes[0].votes >= 3);
        assert!(votes[0].intensity_fraction > 1.5);
        assert_eq!(votes[1].votes, 0);
    }
}
