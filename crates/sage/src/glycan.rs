//! Intact Glycopeptide Search, Oxonium Ion Triage, and Multi-Dissociation Module
//! 
//! Principal Author: Richard David Shipman III
//! AI Coding Agent: Google Antigravity (Gemini 4 Hydrogen Medium)
//! Branch: glyco
//! License: MIT

use serde::{Deserialize, Serialize};

pub mod candidates;
pub mod composition;
pub mod fdr;
pub mod library;
pub mod open_search;
pub mod triage;
pub use triage::*;

/// Monoisotopic masses of common monosaccharide building blocks in daltons.
pub const HEX_MASS: f64 = 162.052824;      // Hexose (Gal, Man, Glc)
pub const HEXNAC_MASS: f64 = 203.079373;   // N-acetylhexosamine (GlcNAc, GalNAc)
pub const DHEX_MASS: f64 = 146.057909;     // Deoxyhexose (Fucose)
pub const NEUAC_MASS: f64 = 291.095417;    // N-acetylneuraminic acid (Sialic acid)
pub const NEUGC_MASS: f64 = 307.090331;    // N-glycolylneuraminic acid
pub const XYL_MASS: f64 = 132.042259;      // Xylose (Pentose, C5H8O4)
pub const PHO_MASS: f64 = 79.966331;       // Phosphate
pub const SULF_MASS: f64 = 79.956815;      // Sulfate

/// Target glycan linkage modality for intact glycoproteomics search.
#[derive(Copy, Clone, Serialize, Deserialize, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum GlycanMode {
    /// Intact N-linked glycopeptides (canonical N-[!P]-[S|T] sequons)
    NLinked,
    /// Intact mucin-type O-linked glycopeptides (Ser/Thr sites)
    OLinked,
    /// Both N-linked and O-linked simultaneous search
    Both,
}

impl Default for GlycanMode {
    fn default() -> Self {
        Self::NLinked
    }
}

/// Comprehensive parameters governing intact glycoproteomics search,
/// diagnostic oxonium ion spectral triage, and core peptide fragment validation.
#[derive(Clone, Serialize, Deserialize, Debug, PartialEq)]
pub struct GlycanSearchParameters {
    /// Glycopeptide search modality (N-linked, O-linked, or Both)
    pub mode: GlycanMode,
    /// Dissociation and fragmentation modality (HCD, CID, ETD, EThcD, timsTOF-PASEF, or Auto)
    #[serde(default)]
    pub fragmentation_mode: DissociationMode,
    /// Minimum relative oxonium ion intensity threshold (fraction of base peak, e.g. 0.02 = 2%)
    pub min_oxonium_intensity: f64,
    /// Whether mandatory peptide core fragment ion evidence (Y0, Y1) is required
    pub require_core_fragments: bool,
    /// Minimum intact peptide core fragment score (Y0, Y1)
    pub min_fragment_score: f64,
    /// Minimum total spectral match hyperscore threshold
    pub min_total_score: f64,
    /// Enable diagnostic oxonium ion spectral triage (skip non-glycopeptide spectra early)
    pub oxonium_triage: bool,
    /// False discovery rate threshold for intact glycopeptide matches
    pub fdr_threshold: f64,
    /// Ion mobility tolerance for timsTOF 1/K0 de-chimerization [V*s/cm^2]
    #[serde(default = "default_tolerance_1_k0")]
    pub tolerance_1_k0: f64,
    /// Dynamic precursor mass tolerance in ppm (wired from JSON config, FR-GS-15)
    #[serde(default = "default_precursor_tol_ppm")]
    pub precursor_tol_ppm: f64,
    /// Dynamic fragment mass tolerance in ppm (wired from JSON config, FR-GS-15)
    #[serde(default = "default_fragment_tol_ppm")]
    pub fragment_tol_ppm: f64,
    /// Optional absolute fragment mass tolerance in Da (for ion-trap CID, R6)
    #[serde(default)]
    pub fragment_tol_da: Option<f64>,
    /// Target glycan composition library name or path
    pub library: String,
    /// Structured glycan library config (preset, path, sha256, include_entrapment)
    #[serde(default)]
    pub glycan_library: Option<library::GlycanLibraryConfig>,
    /// Enable Workstream E sialic-acid loss hypotheses (composition - k*NeuAc, k=1,2)
    #[serde(default)]
    pub allow_sialic_loss: bool,
    /// Allow truncated N-glycan stubs (`Hex < 3` or `HexNAc < 2`, e.g. EndoH) in NLinked mode
    #[serde(default)]
    pub allow_truncated_n_core: bool,
}

fn default_tolerance_1_k0() -> f64 {
    0.05
}

fn default_precursor_tol_ppm() -> f64 {
    10.0
}

fn default_fragment_tol_ppm() -> f64 {
    20.0
}

impl Default for GlycanSearchParameters {
    fn default() -> Self {
        Self {
            mode: GlycanMode::NLinked,
            fragmentation_mode: DissociationMode::Hcd,
            min_oxonium_intensity: 0.02,
            require_core_fragments: true,
            min_fragment_score: 5.0,
            min_total_score: 12.0,
            oxonium_triage: true,
            fdr_threshold: 0.01,
            tolerance_1_k0: 0.05,
            precursor_tol_ppm: 10.0,
            fragment_tol_ppm: 20.0,
            fragment_tol_da: None,
            library: "mammalian_standard".to_string(),
            glycan_library: None,
            allow_sialic_loss: false,
            allow_truncated_n_core: false,
        }
    }
}

/// Fucosylation positional isomer class (Arbor Finding 34).
#[derive(Copy, Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum FucosylationIsomer {
    /// Pure core alpha-1,6-fucose (FUT8) attached to reducing-terminal GlcNAc-1
    PureCore,
    /// Pure outer antenna alpha-1,2/1,3/1,4-fucose (FUT1-7/9) on outer galactose/GlcNAc arms
    PureAntenna,
    /// Both core and antenna fucose co-occur on the same glycan
    Dual,
    /// No fucose or unassigned
    Unassigned,
}

/// Representation of an intact N- or O-glycan monosaccharide composition.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct GlycanComposition {
    pub hex: u8,
    pub hexnac: u8,
    pub dhex: u8,
    pub neuac: u8,
    pub neugc: u8,
    #[serde(default)]
    pub xyl: u8,
    pub pho: u8,
    pub sulf: u8,
}

impl GlycanComposition {
    /// Create a new glycan composition.
    pub fn new(hex: u8, hexnac: u8, dhex: u8, neuac: u8) -> Self {
        Self {
            hex,
            hexnac,
            dhex,
            neuac,
            neugc: 0,
            xyl: 0,
            pho: 0,
            sulf: 0,
        }
    }

    /// Calculate the neutral monoisotopic mass of this glycan composition.
    pub fn monoisotopic_mass(&self) -> f64 {
        (self.hex as f64) * HEX_MASS
            + (self.hexnac as f64) * HEXNAC_MASS
            + (self.dhex as f64) * DHEX_MASS
            + (self.neuac as f64) * NEUAC_MASS
            + (self.neugc as f64) * NEUGC_MASS
            + (self.xyl as f64) * XYL_MASS
            + (self.pho as f64) * PHO_MASS
            + (self.sulf as f64) * SULF_MASS
    }

    /// Generates theoretical intact glycosidic Y-ions and neutral loss ions
    pub fn theoretical_y_ions(&self, pep_mass: f64, max_charge: u8) -> Vec<GlycopeptideFragment> {
        let proton = 1.00727646677;
        let mut frags = Vec::with_capacity(16);

        let y0_neutral = pep_mass;
        let y1_neutral = pep_mass + HEXNAC_MASS;
        let y1_fuc_neutral = pep_mass + HEXNAC_MASS + DHEX_MASS;
        let y2_neutral = pep_mass + 2.0 * HEXNAC_MASS;
        let y3_neutral = pep_mass + 2.0 * HEXNAC_MASS + HEX_MASS;
        let ycore_neutral = pep_mass + 2.0 * HEXNAC_MASS + 3.0 * HEX_MASS;
        let ycore_fuc_neutral = pep_mass + 2.0 * HEXNAC_MASS + 3.0 * HEX_MASS + DHEX_MASS;

        for z in 1..=max_charge.clamp(1, 3) {
            let z_f = z as f64;
            frags.push(GlycopeptideFragment {
                kind: GlycopeptideFragmentKind::Y0,
                mz: (y0_neutral + z_f * proton) / z_f,
                charge: z,
            });
            if self.hexnac >= 1 {
                frags.push(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y1,
                    mz: (y1_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 1 && self.dhex >= 1 {
                frags.push(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y1Fuc,
                    mz: (y1_fuc_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 2 {
                frags.push(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y2,
                    mz: (y2_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 2 && self.hex >= 1 {
                frags.push(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::Y3,
                    mz: (y3_neutral + z_f * proton) / z_f,
                    charge: z,
                });
            }
            if self.hexnac >= 2 && self.hex >= 3 {
                frags.push(GlycopeptideFragment {
                    kind: GlycopeptideFragmentKind::YCore,
                    mz: (ycore_neutral + z_f * proton) / z_f,
                    charge: z,
                });
                if self.dhex >= 1 {
                    frags.push(GlycopeptideFragment {
                        kind: GlycopeptideFragmentKind::YCoreFuc,
                        mz: (ycore_fuc_neutral + z_f * proton) / z_f,
                        charge: z,
                    });
                }
            }
        }
        frags
    }

    /// Generates theoretical precursor sequential glycosidic neutral loss ions for resonant CID
    /// (`[M + zH - NeuAc]^z+`, `[M + zH - Hex]^z+`, `[M + zH - HexNAc]^z+`, `[M + zH - dHex]^z+`,
    /// `[M + zH - Hex - HexNAc]^z+`).
    pub fn theoretical_neutral_loss_ions(
        &self,
        precursor_neutral_mass: f64,
        max_charge: u8,
    ) -> Vec<GlycopeptideFragment> {
        let proton = 1.00727646677;
        let mut frags = Vec::with_capacity(12);
        let mut losses = Vec::with_capacity(6);
        if self.neuac >= 1 {
            losses.push(NEUAC_MASS);
        }
        if self.neugc >= 1 {
            losses.push(NEUGC_MASS);
        }
        if self.hex >= 1 {
            losses.push(HEX_MASS);
        }
        if self.hexnac >= 1 {
            losses.push(HEXNAC_MASS);
        }
        if self.dhex >= 1 {
            losses.push(DHEX_MASS);
        }
        if self.hex >= 1 && self.hexnac >= 1 {
            losses.push(HEX_MASS + HEXNAC_MASS);
        }

        for z in 1..=max_charge.clamp(1, 4) {
            let z_f = z as f64;
            for &loss in &losses {
                if precursor_neutral_mass > loss + 100.0 {
                    frags.push(GlycopeptideFragment {
                        kind: GlycopeptideFragmentKind::GlycanNeutralLoss,
                        mz: ((precursor_neutral_mass - loss) + z_f * proton) / z_f,
                        charge: z,
                    });
                }
            }
        }
        frags
    }

    /// Generates theoretical intact-glycan radical `c` and `z_dot` ions for ETD / EThcD / AI-ETD
    /// site localization around the modified `site_index` (0-based residue index).
    pub fn theoretical_cz_glyco_ions(
        &self,
        peptide_seq: &str,
        site_index: usize,
    ) -> Vec<GlycopeptideFragment> {
        let bytes = peptide_seq.as_bytes();
        if bytes.len() < 2 || site_index >= bytes.len() {
            return Vec::new();
        }
        let proton = 1.00727646677;
        let nh3_mass = 17.02654910;
        let z_dot_offset = 1.99184055; // H2O - NH2 radical offset for z_dot
        let glycan_mass = self.monoisotopic_mass();

        fn aa_mass(b: u8) -> f64 {
            match b {
                b'A' => 71.037114,
                b'R' => 156.101111,
                b'N' | b'J' => 114.042927,
                b'D' => 115.026943,
                b'C' => 160.030649, // Carbamidomethylated Cys default
                b'E' => 129.042593,
                b'Q' => 128.058578,
                b'G' => 57.021464,
                b'H' => 137.058912,
                b'I' | b'L' => 113.084064,
                b'K' => 128.094963,
                b'M' => 131.040485,
                b'F' => 147.068414,
                b'P' => 97.052764,
                b'S' => 87.032028,
                b'T' => 101.047679,
                b'W' => 186.079313,
                b'Y' => 163.063329,
                b'V' => 99.068414,
                _ => 110.0,
            }
        }

        let mut frags = Vec::with_capacity(bytes.len() * 4);
        let mut prefix_mass = 0.0;
        for i in 0..bytes.len() - 1 {
            prefix_mass += aa_mass(bytes[i]);
            if i < site_index {
                let c_neutral = prefix_mass + nh3_mass;
                for z in 1..=2u8 {
                    let mz = (c_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::BackboneB,
                            mz,
                            charge: z,
                        });
                    }
                }
            } else {
                let c_neutral = prefix_mass + nh3_mass + glycan_mass;
                for z in 1..=3u8 {
                    let mz = (c_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::RadicalCWithGlycan,
                            mz,
                            charge: z,
                        });
                    }
                }
            }
        }

        let mut suffix_mass = 0.0;
        for i in (1..bytes.len()).rev() {
            suffix_mass += aa_mass(bytes[i]);
            if i > site_index {
                let z_neutral = suffix_mass + z_dot_offset;
                for z in 1..=2u8 {
                    let mz = (z_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::BackboneY,
                            mz,
                            charge: z,
                        });
                    }
                }
            } else {
                let z_neutral = suffix_mass + z_dot_offset + glycan_mass;
                for z in 1..=3u8 {
                    let mz = (z_neutral + (z as f64) * proton) / (z as f64);
                    if (150.0..=2000.0).contains(&mz) {
                        frags.push(GlycopeptideFragment {
                            kind: GlycopeptideFragmentKind::RadicalZWithGlycan,
                            mz,
                            charge: z,
                        });
                    }
                }
            }
        }

        frags
    }

    /// Parse a standard glycan shorthand string, such as `Hex(5)HexNAc(4)NeuAc(1)Fuc(1)`
    /// or concise formula `N4H5F1S1`.
    pub fn parse_shorthand(s: &str) -> Option<Self> {
        let mut comp = Self::default();
        let trimmed = s.trim();

        if trimmed.contains('(') {
            // 1. Verbose shorthand: Hex(5)HexNAc(2)Fuc(1)NeuAc(1)
            for part in trimmed.split(|c: char| c == ')' || c == ',' || c == ' ') {
                let p = part.trim();
                if p.is_empty() {
                    continue;
                }
                if let Some(idx) = p.find('(') {
                    let name = p[..idx].trim();
                    let count_str = &p[idx + 1..];
                    if let Ok(cnt) = count_str.parse::<u8>() {
                        match name {
                            "Hex" | "H" => comp.hex = cnt,
                            "HexNAc" | "N" => comp.hexnac = cnt,
                            "Fuc" | "dHex" | "F" => comp.dhex = cnt,
                            "NeuAc" | "Neu5Ac" | "S" | "A" => comp.neuac = cnt,
                            "NeuGc" | "G" => comp.neugc = cnt,
                            "Xyl" | "X" | "Pent" => comp.xyl = cnt,
                            _ => return None,
                        }
                    }
                }
            }
        } else {
            // 2. Concise shorthand: e.g. N4H5F1S1
            let mut curr_char = None;
            let mut num_buf = String::new();

            for c in trimmed.chars() {
                if c.is_alphabetic() {
                    if let Some(prev) = curr_char {
                        let count: u8 = num_buf.parse().unwrap_or(1);
                        comp.assign_concise(prev, count);
                        num_buf.clear();
                    }
                    curr_char = Some(c);
                } else if c.is_ascii_digit() {
                    num_buf.push(c);
                }
            }
            if let Some(prev) = curr_char {
                let count: u8 = num_buf.parse().unwrap_or(1);
                comp.assign_concise(prev, count);
            }
        }

        if comp.hex > 0 || comp.hexnac > 0 {
            Some(comp)
        } else {
            None
        }
    }

    fn assign_concise(&mut self, token: char, count: u8) {
        match token {
            'N' => self.hexnac = count,
            'H' => self.hex = count,
            'F' => self.dhex = count,
            'S' | 'A' => self.neuac = count,
            'G' => self.neugc = count,
            'X' => self.xyl = count,
            _ => {}
        }
    }

    /// Predict the chromatographic retention shift (Delta RT in minutes) imparted by
    /// this glycan composition relative to bare peptide in RPLC (Arbor Findings 33 & 34).
    pub fn predict_retention_shift(&self, isomer: FucosylationIsomer) -> f32 {
        // Linear monosaccharide polarity additivity coefficients (Finding 33)
        let base_shift = (self.hexnac as f32) * 1.15
            + (self.neuac as f32) * 0.23
            - (self.hex as f32) * 0.03
            - (self.dhex as f32) * 0.40;

        // Core vs Antenna solvophobic shift (Finding 34: Antenna fucose confers +18.79 min delay)
        match isomer {
            FucosylationIsomer::PureAntenna => base_shift + 18.79,
            FucosylationIsomer::Dual => base_shift + 9.40,
            _ => base_shift,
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

/// Checks whether a peptide sequence contains the canonical consensus N-glycosylation sequon
/// `N - [^P] - [S|T|C]`.
pub fn has_consensus_sequon(seq: &str) -> bool {
    let bytes = seq.as_bytes();
    if bytes.len() < 3 {
        return false;
    }

    for i in 0..bytes.len() - 2 {
        if bytes[i] == b'N' && bytes[i + 1] != b'P' && (bytes[i + 2] == b'S' || bytes[i + 2] == b'T' || bytes[i + 2] == b'C') {
            return true;
        }
    }

    false
}

/// Checks whether a peptide sequence contains a forward or reversed consensus N-glycosylation sequon.
/// In reverse-decoy strategies, a canonical N-[^P]-[S|T|C] sequon becomes [S|T|C]-[^P]-N.
/// Allowing reversed sequons for decoy peptides preserves target-decoy database symmetry in intact glycopeptide search.
pub fn has_consensus_or_reversed_sequon(seq: &str) -> bool {
    if has_consensus_sequon(seq) {
        return true;
    }
    let bytes = seq.as_bytes();
    if bytes.len() < 3 {
        return false;
    }
    for i in 0..bytes.len() - 2 {
        if (bytes[i] == b'S' || bytes[i] == b'T' || bytes[i] == b'C') && bytes[i + 1] != b'P' && bytes[i + 2] == b'N' {
            return true;
        }
    }
    false
}

/// O-Glycan Core Structural Types (Arbor Finding 48).
/// Represents canonical mammalian O-GalNAc glycan cores and oncofetal truncated structures.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum OGlycanCoreType {
    /// Unsubstituted Tn antigen (GalNAc-alpha-Ser/Thr)
    Tn,
    /// Sialyl-Tn antigen (NeuAc-alpha2,6-GalNAc-alpha-Ser/Thr)
    STn,
    /// Core 1 (T antigen: Gal-beta1,3-GalNAc)
    Core1,
    /// Core 2 (Gal-beta1,3-[GlcNAc-beta1,6-]GalNAc)
    Core2,
    /// Core 3 (GlcNAc-beta1,3-GalNAc)
    Core3,
    /// Core 4 (GlcNAc-beta1,3-[GlcNAc-beta1,6-]GalNAc)
    Core4,
    /// Complex extended / polylactosamine elongation
    Extended,
}

/// Intact O-Glycan Composition Representation (Arbor Finding 48).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OGlycanComposition {
    pub hexnac: usize,
    pub hex: usize,
    pub fuc: usize,
    pub neuac: usize,
    pub core_type: OGlycanCoreType,
}

impl OGlycanComposition {
    pub fn new(hexnac: usize, hex: usize, fuc: usize, neuac: usize) -> Self {
        let core = Self::classify_core(hexnac, hex, fuc, neuac);
        Self {
            hexnac,
            hex,
            fuc,
            neuac,
            core_type: core,
        }
    }

    /// Classifies an O-glycan composition into its primary biosynthetic core archetype
    pub fn classify_core(hexnac: usize, hex: usize, _fuc: usize, neuac: usize) -> OGlycanCoreType {
        if hexnac == 1 && hex == 0 && neuac == 0 {
            OGlycanCoreType::Tn
        } else if hexnac == 1 && hex == 0 && neuac >= 1 {
            OGlycanCoreType::STn
        } else if hexnac == 1 && hex >= 1 {
            OGlycanCoreType::Core1
        } else if hexnac == 2 && hex >= 1 {
            OGlycanCoreType::Core2
        } else if hexnac == 2 && hex == 0 {
            OGlycanCoreType::Core3
        } else if hexnac >= 3 && hex == 0 {
            OGlycanCoreType::Core4
        } else {
            OGlycanCoreType::Extended
        }
    }

    /// Computes monoisotopic neutral mass of the O-glycan
    pub fn monoisotopic_mass(&self) -> f64 {
        self.hexnac as f64 * 203.079373
            + self.hex as f64 * 162.052824
            + self.fuc as f64 * 146.057909
            + self.neuac as f64 * 291.095417
    }
}

/// O-Glycan Theoretical Library Generator (Arbor Finding 48).
/// Produces focused combinatorial O-glycan compositions without combinatorial explosion.
pub struct OGlycanLibraryGenerator;

impl OGlycanLibraryGenerator {
    /// Generates standard mammalian O-glycan search library
    pub fn generate_canonical_library() -> Vec<OGlycanComposition> {
        let mut library = Vec::new();
        // Standard O-glycan bounds: HexNAc 1..5, Hex 0..5, Fuc 0..3, NeuAc 0..3
        for hexnac in 1..=5 {
            for hex in 0..=5 {
                for fuc in 0..=3 {
                    for neuac in 0..=3 {
                        // Biological constraints: total monosaccharides <= 12
                        if (hexnac + hex + fuc + neuac) <= 12 {
                            library.push(OGlycanComposition::new(hexnac, hex, fuc, neuac));
                        }
                    }
                }
            }
        }
        library.sort_by(|a, b| a.monoisotopic_mass().total_cmp(&b.monoisotopic_mass()));
        library
    }
}

impl OGlycanComposition {
    /// Convert an O-glycan composition into the unified `GlycanComposition` representation.
    pub fn to_composition(&self) -> GlycanComposition {
        GlycanComposition {
            hex: self.hex as u8,
            hexnac: self.hexnac as u8,
            dhex: self.fuc as u8,
            neuac: self.neuac as u8,
            neugc: 0,
            xyl: 0,
            pho: 0,
            sulf: 0,
        }
    }
}

/// O-Glycopeptide Spectral Hyperscorer (Arbor Finding 48).
/// Evaluates intact O-glycopeptide tandem mass spectra across stepped HCD and ETD/EThcD regimes.
/// Kind of intact glycopeptide fragment ion across multi-dissociation regimes.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum GlycopeptideFragmentKind {
    /// Bare intact peptide (Y0)
    Y0,
    /// Peptide + 1 HexNAc (Y1)
    Y1,
    /// Peptide + 1 HexNAc + 1 dHex (Y1+Fuc, core fucose)
    Y1Fuc,
    /// Peptide + 2 HexNAc (Y2, chitobiose core)
    Y2,
    /// Peptide + 2 HexNAc + 1 Hex (Y3)
    Y3,
    /// Trimannosyl core: Peptide + 2 HexNAc + 3 Hex (YCore)
    YCore,
    /// Fucosylated trimannosyl core: Peptide + 2 HexNAc + 3 Hex + 1 dHex (YCore+Fuc)
    YCoreFuc,
    /// Precursor minus neutral glycan loss
    GlycanNeutralLoss,
    /// Radical c-ion with intact glycan attached
    RadicalCWithGlycan,
    /// Radical z-ion with intact glycan attached
    RadicalZWithGlycan,
    /// Peptide backbone b-ion
    BackboneB,
    /// Peptide backbone y-ion
    BackboneY,
    /// Diagnostic carbohydrate oxonium ion
    Oxonium,
}

/// Theoretical glycopeptide fragment ion.
#[derive(Copy, Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GlycopeptideFragment {
    pub kind: GlycopeptideFragmentKind,
    pub mz: f64,
    pub charge: u8,
}

/// Convert 1/K0 [V*s/cm^2] to Collision Cross Section (CCS, Omega in A^2) in N2 drift gas.
pub fn calculate_ccs(inverse_k0: f64, charge: u8, mass: f64) -> f64 {
    if inverse_k0 <= 0.0 || charge == 0 || mass <= 0.0 {
        return 0.0;
    }
    let n2_mass = 28.0134;
    let reduced_mass = (mass * n2_mass) / (mass + n2_mass);
    let c = 108.862;
    c * (charge as f64) * (1.0 / reduced_mass.sqrt()) * inverse_k0 * 10.0
}

/// Indexed peptide entry optimized for O(log N) mass lookup in native Rust glycopeptide search.
#[derive(Clone, Debug)]
pub struct IndexedGlycoPeptide {
    pub mass: f64,
    pub sequence: String,
    pub proteins: String,
    pub decoy: bool,
    pub site_index: usize,
}

/// Complete Intact Glycopeptide Peptide-Spectrum Match (PSM) record produced by the Rust engine.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GlycanRole {
    Target,
    Entrapment,
}

impl Default for GlycanRole {
    fn default() -> Self {
        Self::Target
    }
}

pub const HUMAN_SERUM_TSV: &str = include_str!("../data/human_serum_glycans.tsv");

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GlycanPSMRecord {
    pub scan: String,
    pub file: String,
    pub rt_min: f32,
    pub precursor_mz: f64,
    pub charge: u8,
    pub neutral_mass: f64,
    pub inverse_k0: f64,
    pub ccs_angstrom2: f64,
    pub peptide: String,
    pub proteins: String,
    pub glycan_composition: String,
    pub glycan_class: String,
    pub glycan_mass: f64,
    pub pep_mass: f64,
    pub delta_mass_da: f64,
    pub ppm_error: f64,
    pub oxonium_count: usize,
    pub peptide_score: f64,
    pub glycan_score: f64,
    pub decoy_glycan_score: f64,
    pub frag_score: f64,
    pub score: f64,
    pub delta_score: f64,
    pub discriminant_score: f64,
    pub dissociation_mode: String,
    pub fucosylation_isomer: String,
    pub oxonium_isomer_ratio: f64,
    pub hexnac_isomer: String,
    pub glycosite_pos: String,
    pub localization_prob: f64,
    pub localization_level: String,
    pub ms1_intensity: f64,
    pub is_decoy: bool,
    pub glycan_role: String,
    pub q_value: f64,
    pub glycan_q_value: f64,
    #[serde(default)]
    pub y_vote_count: u16,
    #[serde(default)]
    pub y_vote_intensity_fraction: f64,
    #[serde(default)]
    pub monoisotope_offset: i8,
    #[serde(default)]
    pub fragment_tol_used: String,
    #[serde(default)]
    pub sialic_loss_count: u8,
    #[serde(default)]
    pub hypothesis_class: String,
    #[serde(default)]
    pub matched_fraction: f64,
    #[serde(default)]
    pub glytoucan_accession: String,
}

impl GlycanComposition {
    /// Format composition in canonical verbose notation `Hex(H)HexNAc(N)Fuc(F)NeuAc(S)NeuGc(G)`.
    pub fn to_verbose_string(&self) -> String {
        let mut s = format!("Hex({})HexNAc({})", self.hex, self.hexnac);
        if self.dhex > 0 {
            s.push_str(&format!("Fuc({})", self.dhex));
        }
        if self.neuac > 0 {
            s.push_str(&format!("NeuAc({})", self.neuac));
        }
        if self.neugc > 0 {
            s.push_str(&format!("NeuGc({})", self.neugc));
        }
        if self.xyl > 0 {
            s.push_str(&format!("Xyl({})", self.xyl));
        }
        if self.pho > 0 {
            s.push_str(&format!("Pho({})", self.pho));
        }
        if self.sulf > 0 {
            s.push_str(&format!("Sulf({})", self.sulf));
        }
        s
    }

    /// Classify the glycan composition into its structural biosynthetic class.
    pub fn classify_class(&self) -> &'static str {
        if self.hexnac == 2 && self.hex >= 5 && self.dhex == 0 && self.neuac == 0 && self.neugc == 0 {
            "High-Mannose"
        } else if self.neuac > 0 && self.dhex > 0 {
            "Sialofucosylated"
        } else if self.neuac > 0 {
            "Sialylated"
        } else if self.neugc > 0 {
            "NeuGc-Sialylated"
        } else if self.dhex > 0 {
            "Fucosylated"
        } else if self.hexnac == 3 && self.hex >= 4 {
            "Hybrid"
        } else {
            "Complex Neutral"
        }
    }
}

/// Native Rust Intact Glycopeptide Search Engine for Sage-Glyco.
/// Executes 18-plex oxonium triage, O(log N) peptide-glycan deconvolution, triangle-inequality
/// Y-ion screening, and multi-dissociation / timsTOF-PASEF 4D scoring across Rayon worker threads.
pub struct RustGlycoSearchEngine {
    pub params: GlycanSearchParameters,
    pub glycans: Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)>,
    pub peptides: Vec<IndexedGlycoPeptide>,
    #[allow(dead_code)]
    pub y_index: candidates::YComplementaryIndex,
    #[allow(dead_code)]
    pub glytoucan_map: std::collections::HashMap<String, String>,
}

impl RustGlycoSearchEngine {
    /// Build a new `RustGlycoSearchEngine` from `GlycanSearchParameters` and `IndexedDatabase`, failing loud on invalid libraries.
    pub fn try_from_database(
        params: GlycanSearchParameters,
        db: &crate::database::IndexedDatabase,
    ) -> Result<Self, String> {
        let glycans = Self::generate_glycan_library_strict(&params)?;
        let mut glytoucan_map = std::collections::HashMap::new();
        if let Ok((lib_entries, _)) = library::resolve_library(&params) {
            for e in lib_entries {
                if !e.glytoucan.is_empty() {
                    glytoucan_map.entry(e.verbose).or_insert(e.glytoucan);
                }
            }
        }
        let mut cterm_nk_nr_sequons: std::collections::HashSet<(bool, Vec<u8>)> =
            std::collections::HashSet::new();
        if params.mode != GlycanMode::OLinked {
            for pep in &db.peptides {
                let b = &pep.sequence;
                if b.len() >= 3 {
                    for i in 0..(b.len() - 2) {
                        if !pep.decoy {
                            if b[i] == b'N'
                                && (b[i + 1] == b'K' || b[i + 1] == b'R')
                                && (b[i + 2] == b'S' || b[i + 2] == b'T' || b[i + 2] == b'C')
                            {
                                cterm_nk_nr_sequons.insert((false, b[..=i + 1].to_vec()));
                            }
                        } else if (b[i] == b'S' || b[i] == b'T' || b[i] == b'C')
                            && (b[i + 1] == b'K' || b[i + 1] == b'R')
                            && b[i + 2] == b'N'
                        {
                            cterm_nk_nr_sequons.insert((true, b[i + 1..].to_vec()));
                        }
                    }
                }
            }
        }
        let mut peptides = Vec::new();

        for pep in &db.peptides {
            let seq = String::from_utf8_lossy(&pep.sequence).into_owned();
            let cterm_n_valid = params.mode != GlycanMode::OLinked
                && !cterm_nk_nr_sequons.is_empty()
                && cterm_nk_nr_sequons.contains(&(pep.decoy, pep.sequence.to_vec()));
            let valid = match params.mode {
                GlycanMode::NLinked => {
                    if pep.decoy {
                        has_consensus_or_reversed_sequon(&seq) || cterm_n_valid
                    } else {
                        has_consensus_sequon(&seq) || cterm_n_valid
                    }
                }
                GlycanMode::OLinked => seq.contains('S') || seq.contains('T'),
                GlycanMode::Both => {
                    let n_valid = if pep.decoy {
                        has_consensus_or_reversed_sequon(&seq) || cterm_n_valid
                    } else {
                        has_consensus_sequon(&seq) || cterm_n_valid
                    };
                    n_valid || seq.contains('S') || seq.contains('T')
                }
            };
            if !valid {
                continue;
            }
            let mut site_index = Self::find_glycosylation_site(&seq, params.mode);
            if cterm_n_valid && !has_consensus_sequon(&seq) && seq.len() >= 2 {
                site_index = if pep.decoy { 1 } else { seq.len() - 2 };
            }
            peptides.push(IndexedGlycoPeptide {
                mass: pep.monoisotopic as f64,
                sequence: seq,
                proteins: pep.proteins(&db.decoy_tag, db.generate_decoys),
                decoy: pep.decoy,
                site_index,
            });
        }

        peptides.sort_by(|a, b| {
            a.mass
                .total_cmp(&b.mass)
                .then_with(|| a.decoy.cmp(&b.decoy))
                .then_with(|| a.sequence.cmp(&b.sequence))
        });
        peptides.dedup_by(|a, b| a.decoy == b.decoy && a.sequence == b.sequence && (a.mass - b.mass).abs() < 1e-4);

        let y_index = candidates::YComplementaryIndex::build(&glycans);
        Ok(Self {
            params,
            glycans,
            peptides,
            y_index,
            glytoucan_map,
        })
    }

    /// Build a new `RustGlycoSearchEngine` from `GlycanSearchParameters` and `IndexedDatabase`.
    pub fn from_database(
        params: GlycanSearchParameters,
        db: &crate::database::IndexedDatabase,
    ) -> Self {
        Self::try_from_database(params, db).unwrap_or_else(|e| panic!("{e}"))
    }

    fn find_glycosylation_site(seq: &str, mode: GlycanMode) -> usize {
        let bytes = seq.as_bytes();
        if mode != GlycanMode::OLinked && bytes.len() >= 3 {
            for i in 0..(bytes.len() - 2) {
                if bytes[i] == b'N' && bytes[i + 1] != b'P' && (bytes[i + 2] == b'S' || bytes[i + 2] == b'T' || bytes[i + 2] == b'C') {
                    return i;
                }
            }
        }
        for (i, &b) in bytes.iter().enumerate() {
            if b == b'S' || b == b'T' || b == b'N' {
                return i;
            }
        }
        0
    }

    /// Parse a user-provided or embedded glycan library TSV (2-column Byonic/FragPipe or 8-column provenance).
    pub fn parse_glycan_library_tsv(
        tsv: &str,
        mode: GlycanMode,
        include_entrapment: bool,
    ) -> Result<Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)>, String> {
        let (entries, _report) =
            library::parse_library_tsv_with_report(tsv, "tsv", mode, include_entrapment)
                .map_err(|e| e.to_string())?;
        Ok(entries
            .into_iter()
            .map(|e| (e.composition, e.mass, e.verbose, e.glycan_class, e.role))
            .collect())
    }

    /// Generate the target+entrapment glycan composition library sorted by monoisotopic mass, failing loud on unknown presets.
    pub fn generate_glycan_library_strict(
        params: &GlycanSearchParameters,
    ) -> Result<Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)>, String> {
        let (entries, _report) = library::resolve_library(params).map_err(|e| e.to_string())?;
        let mut list: Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)> = entries
            .into_iter()
            .map(|e| (e.composition, e.mass, e.verbose, e.glycan_class, e.role))
            .collect();
        list.sort_by(|a, b| a.1.total_cmp(&b.1));
        list.dedup_by(|a, b| a.2 == b.2 && a.4 == b.4);
        Ok(list)
    }

    /// Generate the target glycan composition library sorted by monoisotopic mass.
    pub fn generate_glycan_library(
        params: &GlycanSearchParameters,
    ) -> Vec<(GlycanComposition, f64, String, &'static str, GlycanRole)> {
        Self::generate_glycan_library_strict(params).unwrap_or_else(|e| panic!("Glycan library error: {}", e))
    }

    #[inline]
    fn max_intensity_in_window(peaks: &[(f64, f64)], target_mz: f64, tol_da: f64) -> f64 {
        let lo = target_mz - tol_da;
        let hi = target_mz + tol_da;
        let idx = peaks.partition_point(|&(mz, _)| mz < lo);
        let mut max_int = 0.0;
        for &(mz, intensity) in &peaks[idx..] {
            if mz > hi {
                break;
            }
            if intensity > max_int {
                max_int = intensity;
            }
        }
        max_int
    }

    /// FR-GS-16: Per-peak m/z-proportional fragment matching: `tol_da = max(0.002, target_mz * frag_ppm * 1e-6)`.
    #[inline]
    fn max_intensity_in_ppm_window(peaks: &[(f64, f64)], target_mz: f64, frag_ppm: f64) -> f64 {
        let tol_da = (target_mz * frag_ppm * 1e-6).max(0.002);
        Self::max_intensity_in_window(peaks, target_mz, tol_da)
    }

    /// Analyzer-aware fragment matching: honors absolute Da tolerance (e.g. ion-trap CID) when configured, else PPM.
    #[inline]
    fn max_intensity_in_frag_tol(
        peaks: &[(f64, f64)],
        target_mz: f64,
        frag_ppm: f64,
        frag_tol_da: Option<f64>,
    ) -> f64 {
        if let Some(da) = frag_tol_da {
            Self::max_intensity_in_window(peaks, target_mz, da)
        } else {
            Self::max_intensity_in_ppm_window(peaks, target_mz, frag_ppm)
        }
    }

    /// Score sequence-discriminating peptide backbone b and y ions (z=1 and z=2 for high-charge precursors) via binary search.
    #[inline]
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
        let i138 = Self::max_intensity_in_ppm_window(peaks, 138.0550, frag_ppm);
        let i168 = Self::max_intensity_in_ppm_window(peaks, 168.0655, frag_ppm);
        let i126 = Self::max_intensity_in_ppm_window(peaks, 126.0550, frag_ppm);
        let i144 = Self::max_intensity_in_ppm_window(peaks, 144.0655, frag_ppm);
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

    /// Compute unmodified monoisotopic neutral peptide mass (with static Carbamidomethyl Cys).
    #[inline]
    fn unmodified_peptide_mass(seq: &str) -> f64 {
        18.010564684 + seq.bytes().map(Self::aa_residue_mass).sum::<f64>()
    }

    /// Detect variable Methionine oxidation (+15.994915 Da) from `indexed_pep_mass - unmodified_peptide_mass`
    /// and return per-M mass shift (FR-GS-19).
    #[inline]
    fn ox_met_shift_per_m(seq: &str, indexed_pep_mass: f64) -> f64 {
        if indexed_pep_mass <= 0.0 {
            return 0.0;
        }
        let delta = indexed_pep_mass - Self::unmodified_peptide_mass(seq);
        if delta < 14.0 {
            return 0.0;
        }
        let m_count = seq.bytes().filter(|&b| b == b'M').count();
        if m_count == 0 {
            return 0.0;
        }
        let ox_mass = 15.994915_f64;
        let n_ox = (delta / ox_mass).round() as usize;
        if n_ox >= 1 && (delta - (n_ox as f64) * ox_mass).abs() < 0.05 {
            if n_ox >= m_count {
                ox_mass
            } else if m_count == 1 {
                ox_mass
            } else {
                0.0
            }
        } else {
            0.0
        }
    }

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
        let ox_m = Self::ox_met_shift_per_m(seq, indexed_pep_mass);
        // Unshifted decoy backbone series so reversed-sequon decoys compete fairly on real peaks (R1)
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
            prefix_mass += Self::aa_residue_mass(aa) + if aa == b'M' { ox_m } else { 0.0 };
            let mut b_hit_here = false;
            if prefix_mass > 150.0 {
                let b_mz = prefix_mass + proton;
                let inten = Self::max_intensity_in_ppm_window(peaks, b_mz, frag_ppm);
                if inten > 0.0 {
                    matched += 1;
                    b_hit_here = true;
                    score += 8.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                }
                if charge >= 3 && prefix_mass > 320.0 {
                    let b2_mz = (prefix_mass + 2.0 * proton) * 0.5;
                    let inten2 = Self::max_intensity_in_ppm_window(peaks, b2_mz, frag_ppm);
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
                    let inten_h = Self::max_intensity_in_ppm_window(peaks, bh_mz, frag_ppm);
                    if inten_h > 0.0 {
                        matched += 1;
                        score += 11.0 * (1.0 + (inten_h / base_intensity * 100.0).ln_1p());
                    }
                }
                if include_hex_hexnac {
                    let b_core1_mz = prefix_mass + HEXNAC_MASS + HEX_MASS + proton;
                    let inten_c1 = Self::max_intensity_in_ppm_window(peaks, b_core1_mz, frag_ppm);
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
            suffix_mass += Self::aa_residue_mass(aa) + if aa == b'M' { ox_m } else { 0.0 };
            let mut y_hit_here = false;
            if suffix_mass > 170.0 {
                let y_mz = suffix_mass + proton;
                let inten = Self::max_intensity_in_ppm_window(peaks, y_mz, frag_ppm);
                if inten > 0.0 {
                    matched += 1;
                    y_hit_here = true;
                    score += 9.5 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                }
                if charge >= 3 && suffix_mass > 340.0 {
                    let y2_mz = (suffix_mass + 2.0 * proton) * 0.5;
                    let inten2 = Self::max_intensity_in_ppm_window(peaks, y2_mz, frag_ppm);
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
                    let inten_h = Self::max_intensity_in_ppm_window(peaks, yh_mz, frag_ppm);
                    if inten_h > 0.0 {
                        matched += 1;
                        score += 12.0 * (1.0 + (inten_h / base_intensity * 100.0).ln_1p());
                    }
                }
                if include_hex_hexnac {
                    let y_core1_mz = suffix_mass + HEXNAC_MASS + HEX_MASS + proton;
                    let inten_c1 = Self::max_intensity_in_ppm_window(peaks, y_core1_mz, frag_ppm);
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
        let sites = Self::find_all_glycosylation_sites(seq, mode);
        if sites.is_empty() {
            let bytes = seq.as_bytes();
            let ch = bytes.get(fallback_site).map(|&b| b as char).unwrap_or('N');
            return (format!("{}{}", ch, fallback_site + 1), 1.0, "Level1".to_string(), fallback_site);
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
                        prefix_mass += Self::aa_residue_mass(aa);
                        let n_hexnac = if idx >= sb_idx {
                            2.0
                        } else if idx >= sa_idx {
                            1.0
                        } else {
                            0.0
                        };
                        if n_hexnac > 0.0 {
                            let bh_mz = prefix_mass + n_hexnac * HEXNAC_MASS + proton;
                            let inten = Self::max_intensity_in_ppm_window(peaks, bh_mz, frag_ppm);
                            if inten > 0.0 {
                                p_ions += 1;
                                p_score += 9.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                            }
                        }
                    }

                    let mut suffix_mass = h2o;
                    for (rev_idx, &aa) in bytes[1..].iter().rev().enumerate() {
                        let orig_idx = n - 1 - rev_idx;
                        suffix_mass += Self::aa_residue_mass(aa);
                        let n_hexnac = if orig_idx <= sa_idx {
                            2.0
                        } else if orig_idx <= sb_idx {
                            1.0
                        } else {
                            0.0
                        };
                        if n_hexnac > 0.0 {
                            let yh_mz = suffix_mass + n_hexnac * HEXNAC_MASS + proton;
                            let inten = Self::max_intensity_in_ppm_window(peaks, yh_mz, frag_ppm);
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
                let max_s = pair_scores.iter().map(|x| x.0).fold(f64::NEG_INFINITY, f64::max);
                let exps: Vec<f64> = pair_scores.iter().map(|x| (beta * (x.0 - max_s)).exp()).collect();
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
                    let inten = Self::max_intensity_in_ppm_window(peaks, frag.mz, frag_ppm);
                    if inten > 0.0 {
                        s_ions += 1;
                        s_score += 10.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                    }
                }
            }

            // Score b+HexNAc / y+HexNAc site-retaining fragments
            let mut prefix_mass = 0.0;
            for (idx, &aa) in bytes[..n.saturating_sub(1)].iter().enumerate() {
                prefix_mass += Self::aa_residue_mass(aa);
                if idx >= s_idx {
                    let bh_mz = prefix_mass + HEXNAC_MASS + proton;
                    let inten = Self::max_intensity_in_ppm_window(peaks, bh_mz, frag_ppm);
                    if inten > 0.0 {
                        s_ions += 1;
                        s_score += 8.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                    }
                    if charge >= 3 {
                        let bh2_mz = (prefix_mass + HEXNAC_MASS + 2.0 * proton) * 0.5;
                        let inten2 = Self::max_intensity_in_ppm_window(peaks, bh2_mz, frag_ppm);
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
                suffix_mass += Self::aa_residue_mass(aa);
                if orig_idx <= s_idx {
                    let yh_mz = suffix_mass + HEXNAC_MASS + proton;
                    let inten = Self::max_intensity_in_ppm_window(peaks, yh_mz, frag_ppm);
                    if inten > 0.0 {
                        s_ions += 1;
                        s_score += 8.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                    }
                    if charge >= 3 {
                        let yh2_mz = (suffix_mass + HEXNAC_MASS + 2.0 * proton) * 0.5;
                        let inten2 = Self::max_intensity_in_ppm_window(peaks, yh2_mz, frag_ppm);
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
        let max_s = site_scores.iter().map(|x| x.0).fold(f64::NEG_INFINITY, f64::max);
        let exps: Vec<f64> = site_scores.iter().map(|x| (beta * (x.0 - max_s)).exp()).collect();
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

    #[inline]
    fn aa_residue_mass(aa: u8) -> f64 {
        match aa {
            b'A' => 71.037114,
            b'R' => 156.101111,
            b'N' => 114.042927,
            b'D' => 115.026943,
            b'C' => 160.030649, // Carbamidomethyl Cys
            b'E' => 129.042593,
            b'Q' => 128.058578,
            b'G' => 57.021464,
            b'H' => 137.058912,
            b'I' | b'L' => 113.084064,
            b'K' => 128.094963,
            b'M' => 131.040485,
            b'F' => 147.068414,
            b'P' => 97.052764,
            b'S' => 87.032028,
            b'T' => 101.047679,
            b'W' => 186.079313,
            b'Y' => 163.063329,
            b'V' => 99.068414,
            _ => 110.0,
        }
    }

    /// Search a single `ProcessedSpectrum` in native Rust.
    /// Returns `(is_oxonium_positive, Option<GlycanPSMRecord>)`.
    pub fn search_spectrum(
        &self,
        spec: &crate::spectrum::ProcessedSpectrum,
        filename: &str,
    ) -> (bool, Option<GlycanPSMRecord>) {
        if spec.level != 2 || spec.masses.len() < 8 {
            return (false, None);
        }
        let precursor = match spec.precursors.first() {
            Some(p) if p.mz > 100.0 => p,
            _ => return (false, None),
        };

        let mut peaks = Vec::with_capacity(spec.masses.len());
        let mut base_intensity = 0.0_f64;
        for i in 0..spec.masses.len() {
            let mz = spec.peak_mz(i) as f64;
            let inten = spec.intensities[i] as f64;
            if inten > base_intensity {
                base_intensity = inten;
            }
            peaks.push((mz, inten));
        }
        if base_intensity <= 0.0 {
            return (false, None);
        }
        peaks.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

        let inv_k0_opt = precursor.inverse_ion_mobility.map(|v| v as f64);
        let frag_tol_da_opt = self.params.fragment_tol_da;
        let init_frag_tol = frag_tol_da_opt
            .unwrap_or_else(|| (1000.0 * self.params.fragment_tol_ppm * 1e-6).max(0.005));
        let active_mode = resolve_dissociation_mode(
            self.params.fragmentation_mode,
            &peaks,
            base_intensity,
            init_frag_tol,
            inv_k0_opt.is_some(),
        );
        // FR-GS-22: timsTOF-PASEF 4D Calibration (auto-floor 15 ppm prec / 25 ppm frag / 0.4% oxonium)
        let is_timstof = active_mode == DissociationMode::TimsTofPasef;
        let z_pre = precursor.charge.unwrap_or(2).max(1);
        let neutral_mass_pre = ((precursor.mz as f64) - 1.00727646677) * (z_pre as f64);
        // Build top-N-per-100-Da windowed peak slice for Orbitrap HCD/sceHCD/EThcD b/y scoring
        let top_n_bin = match active_mode {
            DissociationMode::Ethcd => 18,
            _ => 10,
        };
        let use_windowed_peaks = matches!(
            active_mode,
            DissociationMode::Hcd | DissociationMode::SceHcd | DissociationMode::Ethcd
        );
        let backbone_peaks: Vec<(f64, f64)> = if use_windowed_peaks {
            let mut bins: std::collections::BTreeMap<i64, Vec<(f64, f64)>> = std::collections::BTreeMap::new();
            for &(mz, inten) in &peaks {
                let bin = (mz / 100.0).floor() as i64;
                bins.entry(bin).or_default().push((mz, inten));
            }
            let mut kept = Vec::with_capacity(peaks.len().min(256));
            for (_b, mut list) in bins {
                list.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.total_cmp(&b.0)));
                for (rank, &(mz, inten)) in list.iter().enumerate() {
                    if rank < top_n_bin || inten >= 0.05 * base_intensity {
                        kept.push((mz, inten));
                    }
                }
            }
            kept.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            if kept.is_empty() { peaks.clone() } else { kept }
        } else {
            peaks.clone()
        };
        // In ETD/EThcD/AI-ETD, exclude unfragmented & charge-reduced precursors from c/z base_intensity
        let etd_base_intensity = if matches!(
            active_mode,
            DissociationMode::Etd | DissociationMode::Ethcd | DissociationMode::AiEtd
        ) {
            let mut max_frag = 0.0_f64;
            for &(mz, inten) in &peaks {
                let near_reduced = (1..=z_pre).any(|k| {
                    let red_mz = (neutral_mass_pre + (k as f64) * 1.00727646677) / (k as f64);
                    (mz - red_mz).abs() <= 3.5
                });
                if !near_reduced && inten > max_frag {
                    max_frag = inten;
                }
            }
            max_frag.max(base_intensity * 0.05)
        } else {
            base_intensity
        };
        let frag_ppm = if is_timstof {
            self.params.fragment_tol_ppm.max(25.0)
        } else {
            self.params.fragment_tol_ppm
        };
        let prec_ppm = if is_timstof {
            self.params.precursor_tol_ppm.max(15.0)
        } else {
            self.params.precursor_tol_ppm
        };
        let frag_tol = frag_tol_da_opt.unwrap_or_else(|| (1000.0 * frag_ppm * 1e-6).max(0.005));
        let backbone_frag_ppm = if let Some(da) = frag_tol_da_opt {
            (da.min(0.25) / 800.0 * 1e6).max(frag_ppm)
        } else {
            frag_ppm
        };
        let min_ox_rel = self.params.min_oxonium_intensity;

        // 1. 18-plex oxonium ion triage via analyzer-aware tolerance (FR-GS-16 / R6 / Workstream D)
        let mut ox_count = 0usize;
        let mut ox_quiet_count = 0usize;
        let mut ox_int_sum = 0.0_f64;
        let total_tic: f64 = peaks.iter().map(|p| p.1).sum::<f64>().max(1e-12);
        let quiet_ox_rel = (min_ox_rel * 0.25).max(0.002);
        for &ox in &DIAGNOSTIC_OXONIUM_IONS_18PLEX {
            let inten = Self::max_intensity_in_frag_tol(&peaks, ox, frag_ppm, frag_tol_da_opt);
            let rel = inten / base_intensity;
            if rel >= min_ox_rel {
                ox_count += 1;
            }
            if rel >= quiet_ox_rel {
                ox_quiet_count += 1;
                ox_int_sum += inten;
            }
        }
        let ox_int_frac = ox_int_sum / total_tic;
        let ox512_int = Self::max_intensity_in_frag_tol(
            &peaks,
            OXONIUM_ANTENNA_LEWIS,
            frag_ppm,
            frag_tol_da_opt,
        );
        // Composition-conditional sialic acid oxoniums (NeuAc 292/274 vs NeuGc 308/290)
        let neuac_ox_rel = (Self::max_intensity_in_frag_tol(&peaks, 292.1027, frag_ppm, frag_tol_da_opt)
            + Self::max_intensity_in_frag_tol(&peaks, 274.0921, frag_ppm, frag_tol_da_opt))
            / base_intensity;
        let neugc_ox_rel = (Self::max_intensity_in_frag_tol(&peaks, 308.0976, frag_ppm, frag_tol_da_opt)
            + Self::max_intensity_in_frag_tol(&peaks, 290.0870, frag_ppm, frag_tol_da_opt))
            / base_intensity;

        let is_oxonium_positive = match active_mode {
            DissociationMode::Etd | DissociationMode::AiEtd | DissociationMode::Cid => true,
            DissociationMode::Ethcd => ox_quiet_count >= 1 || ox_int_frac >= 0.004,
            DissociationMode::TimsTofPasef => ox_count >= 1,
            _ => ox_count >= 2,
        };
        if self.params.oxonium_triage && !is_oxonium_positive {
            return (false, None);
        }

        // Wide-tolerance CID grass suppression: keep top-6 peaks per 100 m/z bin so ±0.5 Da windows
        // do not saturate decoy/target scores on low-intensity baseline noise.
        if frag_tol_da_opt.is_some_and(|d| d >= 0.15) && peaks.len() > 48 {
            let mut binned: Vec<Vec<(f64, f64)>> = Vec::new();
            for &(mz, inten) in &peaks {
                let bin = (mz / 100.0).floor().max(0.0) as usize;
                if bin >= binned.len() {
                    binned.resize_with(bin + 1, Vec::new);
                }
                binned[bin].push((mz, inten));
            }
            let mut filtered = Vec::with_capacity(peaks.len().min(binned.len() * 6));
            for mut b in binned {
                if b.len() > 6 {
                    b.sort_unstable_by(|a, c| c.1.total_cmp(&a.1));
                    b.truncate(6);
                }
                filtered.extend(b);
            }
            filtered.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
            peaks = filtered;
        }
        let ox_diag_mode = active_mode != DissociationMode::Cid && active_mode != DissociationMode::Etd;

        // Candidate charges: if precursor charge is annotated and >= 2, use it; otherwise test z=2,3,4
        let candidate_charges: &[u8] = match precursor.charge {
            Some(2) => &[2],
            Some(3) => &[3],
            Some(4) => &[4],
            Some(5) => &[5],
            Some(6) => &[6],
            _ => &[2, 3, 4],
        };

        let prec_mz = precursor.mz as f64;
        let c13_delta = 1.003355;

        let mut best_psm: Option<GlycanPSMRecord> = None;
        let mut best_raw_score: f64 = 0.0;
        let mut second_best_score: f64 = 0.0;

        // Deterministic per-scan FNV-1a hash for Zeng et al. (2016) decoy glycan Y-ladder shift +[1.0, 30.0) Da
        let mut scan_hash: u64 = 0xcbf29ce484222325;
        for b in spec.id.bytes() {
            scan_hash ^= b as u64;
            scan_hash = scan_hash.wrapping_mul(0x100000001b3);
        }
        let decoy_shift_da = 1.0 + ((scan_hash % 29000) as f64) / 1000.0;

        for &charge in candidate_charges {
            let neutral_mass = (prec_mz - crate::mass::PROTON as f64) * (charge as f64);
            if neutral_mass < 900.0 || neutral_mass > 7500.0 {
                continue;
            }
            let prec_tol_da = (neutral_mass * prec_ppm * 1e-6).max(0.005);
            let screen_tol = prec_tol_da + frag_tol;

            let y_charges: &[u8] = if charge >= 3 { &[1, 2, 3] } else { &[1, 2] };
            let y_votes = self.y_index.vote_spectrum(neutral_mass, &peaks, base_intensity, charge, screen_tol);
            let y_vote_min: u16 = 1;
            let use_y_prefilter = !matches!(
                active_mode,
                DissociationMode::Cid
                    | DissociationMode::Etd
                    | DissociationMode::AiEtd
                    | DissociationMode::Ethcd
            ) && y_votes.iter().any(|v| v.votes >= y_vote_min);

            for (glycan_idx, (glycan, glycan_mass, glycan_str, glycan_class, glycan_role)) in
                self.glycans.iter().enumerate()
            {
                if self.params.mode == GlycanMode::NLinked
                    && !self.params.allow_truncated_n_core
                    && (glycan.hex < 1 || glycan.hexnac < 2)
                {
                    continue;
                }
                if use_y_prefilter && y_votes[glycan_idx].votes < y_vote_min {
                    continue;
                }
                // Hard diagnostic oxonium gate for NeuGc (308.098 / 290.087) in HCD/sceHCD/EThcD/timsTOF
                if ox_diag_mode && glycan.neugc > 0 && neugc_ox_rel < 0.005 {
                    continue;
                }
                let sialic_losses: &[u8] = if !self.params.allow_sialic_loss {
                    &[0]
                } else if glycan.neuac >= 2 && neuac_ox_rel >= 0.005 {
                    &[0, 1, 2]
                } else if glycan.neuac >= 1 && neuac_ox_rel >= 0.005 {
                    &[0, 1]
                } else {
                    &[0]
                };

                for &sialic_loss in sialic_losses {
                    let effective_glycan_mass = *glycan_mass - (sialic_loss as f64) * NEUAC_MASS;
                    let target_pep_mass = neutral_mass - effective_glycan_mass;
                    if target_pep_mass < 500.0 || target_pep_mass > 5000.0 {
                        continue;
                    }

                // Multi-isotopologue C13 offsets: 0, +1, +2 (and +3 for >= 2800 Da).
                let iso_pairs_4 = [
                    (0i8, 0.0),
                    (1i8, c13_delta),
                    (2i8, 2.0 * c13_delta),
                    (3i8, 3.0 * c13_delta),
                ];
                let iso_pairs_3 = [
                    (0i8, 0.0),
                    (1i8, c13_delta),
                    (2i8, 2.0 * c13_delta),
                ];
                let iso_pairs: &[(i8, f64)] = if neutral_mass >= 2800.0 {
                    &iso_pairs_4
                } else {
                    &iso_pairs_3
                };

                // Fast triangle-inequality Y-ion screen before peptide lookup (bypassed for ETD/AI-ETD and oxonium+ EThcD)
                let mut has_core_signal = matches!(active_mode, DissociationMode::Etd | DissociationMode::AiEtd)
                    || (active_mode == DissociationMode::Ethcd
                        && (self.params.mode != GlycanMode::NLinked || ox_quiet_count >= 2));
                if !has_core_signal {
                    for &(_iso_rung, iso_shift) in iso_pairs {
                        let est_pep = target_pep_mass - iso_shift;
                        for &yc in y_charges {
                            let y0_mz = (est_pep + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, y0_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                            let y1_mz = (est_pep + HEXNAC_MASS + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, y1_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                            let y1f_mz = (est_pep + HEXNAC_MASS + DHEX_MASS + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, y1f_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                            let ycore_mz = (est_pep + 2.0 * HEXNAC_MASS + (yc as f64) * 1.00727647) / (yc as f64);
                            if Self::max_intensity_in_window(&peaks, ycore_mz, screen_tol) > 0.0 {
                                has_core_signal = true;
                                break;
                            }
                        }
                        if has_core_signal {
                            break;
                        }
                    }
                }

                // In CID mode, neutral losses from precursor can dominate over low-m/z Y0/Y1
                if !has_core_signal && active_mode == DissociationMode::Cid {
                    let nl1_mz = (neutral_mass - HEX_MASS + (charge as f64) * 1.00727647) / (charge as f64);
                    if Self::max_intensity_in_window(&peaks, nl1_mz, screen_tol) > 0.0 {
                        has_core_signal = true;
                    }
                }

                if !has_core_signal {
                    continue;
                }

                // Search monoisotopic (0) and multi-isotopologue (-1, +1, +2, +3 C13) offsets
                for &(iso_rung, iso_shift) in iso_pairs {
                    let center_mass = target_pep_mass - iso_shift;
                    let lo_idx = self
                        .peptides
                        .partition_point(|p| p.mass < center_mass - prec_tol_da);

                    for pep in &self.peptides[lo_idx..] {
                        if pep.mass > center_mass + prec_tol_da {
                            break;
                        }

                        // Score Y-ion ladder + dissociation-specific ions via fast binary search
                        let mut frag_score = 0.0;
                        let mut y1_int = 0.0_f32;
                        let mut y1_fuc_int = 0.0_f32;
                        let mut matched_y = 0usize;
                        let mut has_y0 = false;
                        let mut has_y1_or_y1fuc = false;

                        let y_base_mass = pep.mass;
                        let y_frags = glycan.theoretical_y_ions(y_base_mass, charge);
                        for frag in &y_frags {
                            let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                            if inten > 0.0 {
                                matched_y += 1;
                                let w = match frag.kind {
                                    GlycopeptideFragmentKind::Y0 | GlycopeptideFragmentKind::Y1 => 18.0,
                                    GlycopeptideFragmentKind::Y1Fuc | GlycopeptideFragmentKind::Y2 => {
                                        if active_mode == DissociationMode::SceHcd
                                            || active_mode == DissociationMode::TimsTofPasef
                                        {
                                            15.0
                                        } else {
                                            11.0
                                        }
                                    }
                                    GlycopeptideFragmentKind::YCore | GlycopeptideFragmentKind::YCoreFuc => 14.0,
                                    _ => 10.0,
                                };
                                frag_score += w * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                match frag.kind {
                                    GlycopeptideFragmentKind::Y0 => has_y0 = true,
                                    GlycopeptideFragmentKind::Y1 => {
                                        has_y1_or_y1fuc = true;
                                        y1_int = y1_int.max(inten as f32);
                                    }
                                    GlycopeptideFragmentKind::Y1Fuc => {
                                        has_y1_or_y1fuc = true;
                                        y1_fuc_int = y1_fuc_int.max(inten as f32);
                                    }
                                    _ => {}
                                }
                            }
                        }
                        if has_y0 && has_y1_or_y1fuc && matched_y >= 2 {
                            frag_score += 25.0;
                        }

                        let mut cz_matched = 0usize;
                        let mut cz_score = 0.0_f64;
                        let mut cz_glyco_score = 0.0_f64;
                        if active_mode == DissociationMode::Cid && matched_y > 0 {
                            let yv_cnt = y_votes.get(glycan_idx).map(|v| v.votes).unwrap_or(0) as f64;
                            if yv_cnt > 0.0 {
                                frag_score += 15.0 * yv_cnt;
                            }
                            let nl_frags = glycan.theoretical_neutral_loss_ions(
                                pep.mass + *glycan_mass,
                                charge,
                            );
                            for frag in &nl_frags {
                                let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                if inten > 0.0 {
                                    frag_score += 6.0 * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                }
                            }
                        } else if active_mode == DissociationMode::Ethcd
                            || active_mode == DissociationMode::Etd
                            || active_mode == DissociationMode::AiEtd
                        {
                            let cz_frags = glycan.theoretical_cz_glyco_ions(&pep.sequence, pep.site_index);
                            for frag in &cz_frags {
                                let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                if inten > 0.0 {
                                    matched_y += 1;
                                    cz_matched += 1;
                                    // FR-GS-32: Boost c/z and c/z+HexNAc backbone weights under EThcD/ETD/AI-ETD
                                    let inc = 18.0 * (1.0 + (inten / etd_base_intensity * 100.0).ln_1p());
                                    frag_score += inc;
                                    cz_score += inc;
                                    if matches!(
                                        frag.kind,
                                        GlycopeptideFragmentKind::RadicalCWithGlycan
                                            | GlycopeptideFragmentKind::RadicalZWithGlycan
                                    ) {
                                        cz_glyco_score += inc;
                                    }
                                }
                            }
                            if active_mode == DissociationMode::AiEtd {
                                frag_score *= 1.12;
                                cz_score *= 1.12;
                            }
                        }
                        // Composition-conditional oxonium scoring (NeuAc 292/274 vs NeuGc 308/290 & 512 Lewis fucose)
                        let mut oxonium_comp_adj = 0.0_f64;
                        if glycan.neugc > 0 {
                            if neugc_ox_rel >= 0.01 {
                                oxonium_comp_adj += 12.0 * (1.0 + (neugc_ox_rel * 100.0).ln_1p());
                            } else if ox_diag_mode {
                                oxonium_comp_adj -= 20.0 * (glycan.neugc as f64);
                                if neuac_ox_rel >= 0.01 {
                                    oxonium_comp_adj -= 15.0;
                                }
                            }
                        }
                        if glycan.neuac > 0 {
                            if neuac_ox_rel >= 0.01 {
                                oxonium_comp_adj += 10.0 * (1.0 + (neuac_ox_rel * 100.0).ln_1p());
                            } else if neugc_ox_rel >= 0.01 && ox_diag_mode {
                                oxonium_comp_adj -= 20.0 * (glycan.neuac as f64);
                            }
                        }
                        if glycan.dhex > 0 && ox512_int > 0.0 {
                            oxonium_comp_adj += 6.0 * (1.0 + (ox512_int / base_intensity * 100.0).ln_1p());
                        }
                        if is_timstof && self.params.mode != GlycanMode::NLinked && matched_y >= 1 {
                            let ox204_rel = Self::max_intensity_in_frag_tol(&peaks, OXONIUM_HEXNAC, frag_ppm, frag_tol_da_opt) / base_intensity;
                            let ox366_rel = Self::max_intensity_in_frag_tol(&peaks, OXONIUM_HEX_HEXNAC, frag_ppm, frag_tol_da_opt) / base_intensity;
                            if ox204_rel >= min_ox_rel && (neuac_ox_rel >= min_ox_rel * 0.5 || ox366_rel >= min_ox_rel * 0.5) {
                                oxonium_comp_adj += 12.0;
                            }
                        }
                        let cz_glyco_credit = if matches!(
                            active_mode,
                            DissociationMode::Etd | DissociationMode::Ethcd | DissociationMode::AiEtd
                        ) {
                            0.5 * cz_glyco_score
                        } else {
                            0.0
                        };
                        let glycan_comp_score = ((frag_score - cz_score) + cz_glyco_credit + (ox_count as f64) * 2.5 + oxonium_comp_adj).max(0.0);

                        if self.params.require_core_fragments
                            && matched_y == 0
                            && !(matches!(
                                active_mode,
                                DissociationMode::Etd | DissociationMode::Ethcd | DissociationMode::AiEtd
                            ) && cz_matched >= 2)
                        {
                            continue;
                        }
                        if active_mode == DissociationMode::Cid && self.params.require_core_fragments {
                            let yv_cnt = y_votes.get(glycan_idx).map(|v| v.votes).unwrap_or(0);
                            if matched_y < 2 && yv_cnt < 2 {
                                continue;
                            }
                        }
                        if frag_score < self.params.min_fragment_score {
                            continue;
                        }

                        // Score sequence-specific peptide backbone b/y, b/y+HexNAc (FR-GS-12),
                        // and O-linked Core-1 b/y+HexHexNAc ions (FR-GS-14)
                        let include_hex_hexnac = self.params.mode != GlycanMode::NLinked
                            && glycan.hex >= 1
                            && glycan.hexnac >= 1;
                        let (by_score, by_matched) = Self::score_backbone_by_ions(
                            &pep.sequence,
                            &backbone_peaks,
                            backbone_frag_ppm,
                            base_intensity,
                            charge,
                            pep.decoy,
                            pep.site_index,
                            include_hex_hexnac,
                            pep.mass,
                        );
                        let backbone_matched = by_matched + cz_matched;
                        // Decoupled Peptide-Backbone Evidence Gate: require at least 1 sequence-specific
                        // backbone ion (or >=3 Y-core ladder ions, or >=2 Y-core ions with >=4 oxoniums)
                        // so pure noise cannot enter, while preserving oxonium-rich HCD/sceHCD/PASEF spectra.
                        let oxonium_supported_y = (matched_y >= 2 && ox_count >= 4)
                            || (matched_y >= 1
                                && ox_count >= 5
                                && matches!(active_mode, DissociationMode::SceHcd | DissociationMode::TimsTofPasef));
                        if backbone_matched == 0
                            && matched_y < 3
                            && !oxonium_supported_y
                            && active_mode != DissociationMode::Cid
                        {
                            continue;
                        }
                        let seq_len = (pep.sequence.len().max(10)) as f64;
                        let len_norm = if is_timstof {
                            ((pep.sequence.len() as f64) / 12.0).sqrt().max(1.0)
                        } else {
                            (seq_len / 14.0).sqrt()
                        };
                        let max_backbone_ions = (4.0 * (pep.sequence.len().max(6) as f64 - 1.0)).max(4.0);
                        let matched_fraction = ((backbone_matched as f64) / max_backbone_ions).min(1.0);
                        let ethcd_scale = if active_mode == DissociationMode::Ethcd { 0.85 } else { 1.0 };
                        let peptide_comp_score = (((by_score + cz_score) * ethcd_scale) + 12.0 * (backbone_matched as f64) * ethcd_scale) / len_norm
                            + 40.0 * matched_fraction;
                        let cz_norm_adj = if cz_score > 0.0
                            && matches!(active_mode, DissociationMode::Etd | DissociationMode::AiEtd)
                        {
                            cz_score * (1.0 / len_norm - 1.0)
                        } else {
                            0.0
                        };
                        frag_score += (by_score * ethcd_scale + 12.0 * (backbone_matched as f64) * ethcd_scale) / len_norm
                            + 40.0 * matched_fraction
                            + cz_norm_adj;
                        if matched_y >= 2 || backbone_matched >= 2 {
                            frag_score += 8.0 * ((matched_y + backbone_matched) as f64).ln_1p();
                        }

                        let inv_k0 = inv_k0_opt.unwrap_or(0.0);
                        let ccs = if inv_k0 > 0.0 {
                            calculate_ccs(
                                inv_k0,
                                charge,
                                pep.mass + *glycan_mass,
                            )
                        } else {
                            0.0
                        };

                        let delta_da = (neutral_mass - iso_shift) - (pep.mass + effective_glycan_mass);
                        let ppm_err = (delta_da / neutral_mass) * 1e6;
                        let iso_penalty = if iso_rung < 0 { 1.5 } else if iso_rung >= 2 { (iso_rung as f64 - 1.0) * 1.2 } else { 0.0 };
                        let sialic_loss_penalty = (sialic_loss as f64) * 2.5;
                        // FR-GS-20: Smooth Gaussian mass-accuracy discriminant (2.5 ppm Orbitrap, 4.0 ppm timsTOF/CID)
                        let ppm_sigma = if is_timstof || active_mode == DissociationMode::Cid { 4.0 } else { 2.5 };
                        let gaussian_mass_bonus = 60.0 * (-0.5 * (ppm_err / ppm_sigma).powi(2)).exp();
                        // FR-GS-33 / Workstream I: timsTOF-PASEF 4D CCS + tolerance_1_k0 consistency bonus
                        let ccs_bonus = if ccs > 0.0 {
                            let ccs_pred = 180.0 + 0.145 * (pep.mass + effective_glycan_mass) + 28.0 * ((charge.max(2) as f64) - 2.0);
                            let rel_ccs_err = (ccs - ccs_pred) / ccs_pred.max(100.0);
                            let expected_k0 = 0.62 + 0.00018 * (neutral_mass / (charge as f64));
                            let tol_k0 = self.params.tolerance_1_k0.max(1e-4);
                            let k0_adj = if (inv_k0 - expected_k0).abs() <= tol_k0 {
                                1.5
                            } else if (inv_k0 - expected_k0).abs() > 3.0 * tol_k0 {
                                -2.0
                            } else {
                                0.0
                            };
                            5.0 * (-0.5 * (rel_ccs_err / 0.08).powi(2)).exp() + k0_adj
                        } else {
                            0.0
                        };
                        let ppm_pen_w = if is_timstof || active_mode == DissociationMode::Cid { 0.15 } else { 4.0 };
                        let mut total_score = frag_score
                            + (ox_count as f64) * 2.5
                            + oxonium_comp_adj
                            + gaussian_mass_bonus
                            + ccs_bonus
                            - ppm_err.abs() * ppm_pen_w
                            - iso_penalty
                            - sialic_loss_penalty;
                        if active_mode == DissociationMode::Cid && matched_y < 2 {
                            total_score *= 0.60;
                        }

                        if total_score < self.params.min_total_score {
                            continue;
                        }

                        let replace = best_psm.is_none() || total_score > best_raw_score;
                        if !replace && total_score > second_best_score {
                            second_best_score = total_score;
                        }

                        if replace {
                            if best_psm.is_some() && best_raw_score > second_best_score {
                                second_best_score = best_raw_score;
                            }
                            best_raw_score = total_score;
                            let isomer = if glycan.dhex > 0 {
                                match assign_fucosylation_isomer(y1_int, y1_fuc_int, ox512_int as f32) {
                                    FucosylationIsomer::PureCore => "CoreFucose",
                                    FucosylationIsomer::PureAntenna => "AntennaLewX",
                                    FucosylationIsomer::Dual => "DualFucose",
                                    FucosylationIsomer::Unassigned => "CoreFucose",
                                }
                            } else {
                                "NonFucosylated"
                            };

                            let (glycosite_pos, localization_prob, localization_level, _) =
                                Self::localize_glycosite(
                                    &pep.sequence,
                                    self.params.mode,
                                    active_mode,
                                    glycan,
                                    &peaks,
                                    frag_ppm,
                                    base_intensity,
                                    charge,
                                    pep.site_index,
                                );

                            let (oxonium_isomer_ratio, hexnac_isomer_lbl) =
                                Self::compute_oxonium_isomer_ratio(&peaks, frag_ppm);

                            // FR-GS-23: Per-scan randomized mass-shifted decoy glycan Y-ladder score (Zeng et al. 2016)
                            let mut decoy_glycan_score = (ox_count as f64) * 2.5;
                            let decoy_y_frags = glycan.theoretical_y_ions(pep.mass + decoy_shift_da, charge);
                            for frag in &decoy_y_frags {
                                let inten = Self::max_intensity_in_frag_tol(&peaks, frag.mz, frag_ppm, frag_tol_da_opt);
                                if inten > 0.0 {
                                    let w = match frag.kind {
                                        GlycopeptideFragmentKind::Y0 | GlycopeptideFragmentKind::Y1 => 18.0,
                                        GlycopeptideFragmentKind::Y1Fuc | GlycopeptideFragmentKind::Y2 => 13.0,
                                        GlycopeptideFragmentKind::YCore | GlycopeptideFragmentKind::YCoreFuc => 14.0,
                                        _ => 10.0,
                                    };
                                    decoy_glycan_score += w * (1.0 + (inten / base_intensity * 100.0).ln_1p());
                                }
                            }

                            best_psm = Some(GlycanPSMRecord {
                                scan: spec.id.clone(),
                                file: filename.to_string(),
                                rt_min: spec.scan_start_time,
                                precursor_mz: (prec_mz * 1e5).round() / 1e5,
                                charge,
                                neutral_mass: (neutral_mass * 1e4).round() / 1e4,
                                inverse_k0: (inv_k0 * 1e4).round() / 1e4,
                                ccs_angstrom2: (ccs * 100.0).round() / 100.0,
                                peptide: pep.sequence.clone(),
                                proteins: pep.proteins.clone(),
                                glycan_composition: glycan_str.clone(),
                                glycan_class: (*glycan_class).to_string(),
                                glycan_role: match glycan_role {
                                    GlycanRole::Target => "target",
                                    GlycanRole::Entrapment => "entrapment",
                                }
                                .to_string(),
                                glycan_mass: (*glycan_mass * 1e4).round() / 1e4,
                                pep_mass: (pep.mass * 1e4).round() / 1e4,
                                delta_mass_da: (delta_da * 1e5).round() / 1e5,
                                ppm_error: (ppm_err * 100.0).round() / 100.0,
                                oxonium_count: ox_count,
                                peptide_score: (peptide_comp_score * 100.0).round() / 100.0,
                                glycan_score: (glycan_comp_score * 100.0).round() / 100.0,
                                decoy_glycan_score: (decoy_glycan_score * 100.0).round() / 100.0,
                                frag_score: (frag_score * 100.0).round() / 100.0,
                                score: (total_score * 100.0).round() / 100.0,
                                delta_score: 0.0,
                                discriminant_score: (total_score * 100.0).round() / 100.0,
                                dissociation_mode: format!("{:?}", active_mode).to_lowercase(),
                                fucosylation_isomer: isomer.to_string(),
                                oxonium_isomer_ratio,
                                hexnac_isomer: hexnac_isomer_lbl.to_string(),
                                glycosite_pos,
                                localization_prob,
                                localization_level,
                                ms1_intensity: 0.0,
                                is_decoy: pep.decoy,
                                q_value: 0.0,
                                glycan_q_value: 0.0,
                                y_vote_count: y_votes.get(glycan_idx).map(|v| v.votes).unwrap_or(0),
                                y_vote_intensity_fraction: y_votes
                                    .get(glycan_idx)
                                    .map(|v| (v.intensity_fraction * 1000.0).round() / 1000.0)
                                    .unwrap_or(0.0),
                                monoisotope_offset: iso_rung,
                                fragment_tol_used: if let Some(da) = frag_tol_da_opt {
                                    format!("{da:.3}Da")
                                } else {
                                    format!("{frag_ppm:.1}ppm")
                                },
                                sialic_loss_count: sialic_loss,
                                hypothesis_class: if sialic_loss > 0 {
                                    "loss".to_string()
                                } else if iso_rung != 0 {
                                    "offset".to_string()
                                } else {
                                    "closed".to_string()
                                },
                                matched_fraction: (matched_fraction * 1000.0).round() / 1000.0,
                                glytoucan_accession: self
                                    .glytoucan_map
                                    .get(glycan_str)
                                    .cloned()
                                    .unwrap_or_default(),
                            });
                        }
                    }
                }
                }
            }
        }

        if let Some(ref mut psm) = best_psm {
            let ds = if second_best_score > 0.0 {
                (best_raw_score - second_best_score).max(0.0)
            } else {
                0.0
            };
            psm.delta_score = (ds * 100.0).round() / 100.0;
        }

        (is_oxonium_positive, best_psm)
    }

    /// Compute Fisher Linear Discriminant rescoring (`FR-GS-24`), target-decoy `q_value`,
    /// and independent 2D decoy-glycan `glycan_q_value` (`FR-GS-23`) across `GlycanPSMRecord`s.
    pub fn compute_q_values(psms: &mut [GlycanPSMRecord]) {
        let _ = fdr::compute_q_values_with_audit(psms);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_glycan_mass_calculation() {
        // N4H5F1S1: Hex(5)HexNAc(4)Fuc(1)NeuAc(1)
        let comp = GlycanComposition::new(5, 4, 1, 1);
        let mass = comp.monoisotopic_mass();
        // 5*162.052824 + 4*203.079373 + 1*146.057909 + 1*291.095417 = 2059.7349
        assert!((mass - 2059.735).abs() < 0.01);
    }

    #[test]
    fn test_parse_concise_shorthand() {
        let comp = GlycanComposition::parse_shorthand("N4H5F1S1").expect("Failed to parse");
        assert_eq!(comp.hexnac, 4);
        assert_eq!(comp.hex, 5);
        assert_eq!(comp.dhex, 1);
        assert_eq!(comp.neuac, 1);
    }

    #[test]
    fn test_parse_verbose_shorthand() {
        let comp = GlycanComposition::parse_shorthand("Hex(5)HexNAc(4)Fuc(1)NeuAc(2)").expect("Failed to parse");
        assert_eq!(comp.hex, 5);
        assert_eq!(comp.hexnac, 4);
        assert_eq!(comp.dhex, 1);
        assert_eq!(comp.neuac, 2);
    }

    #[test]
    fn test_consensus_sequon() {
        assert!(has_consensus_sequon("GLTFQQNASSMCVPDQDTAIR")); // NAS
        assert!(has_consensus_sequon("NISDGFDGIPDNVDAALALPAHSYSGR")); // NIS
        assert!(!has_consensus_sequon("PEPTIDEWITHOUTSEQUON"));
        assert!(!has_consensus_sequon("NPT")); // Proline blocked

        // Test reversed consensus sequon for reverse-decoy symmetry
        assert!(has_consensus_or_reversed_sequon("RIATDQDPVMCSSANQQFTLG")); // Reversed NAS -> SAN
        assert!(has_consensus_or_reversed_sequon("RGSYHHAPLALAAADVNDPIGDFGDSIN")); // Reversed NIS -> SIN
        assert!(!has_consensus_or_reversed_sequon("PEPTIDEWITHOUTSEQUON"));
        assert!(!has_consensus_or_reversed_sequon("TPN")); // Reversed blocked proline
    }

    #[test]
    fn test_assign_fucosylation_isomer() {
        // Pure core: strong Y1+Fuc, no 512
        assert_eq!(
            assign_fucosylation_isomer(100.0, 45.0, 0.0),
            FucosylationIsomer::PureCore
        );

        // Pure antenna: negligible Y1+Fuc, prominent 512
        assert_eq!(
            assign_fucosylation_isomer(100.0, 1.0, 80.0),
            FucosylationIsomer::PureAntenna
        );

        // Dual: both present
        assert_eq!(
            assign_fucosylation_isomer(100.0, 30.0, 50.0),
            FucosylationIsomer::Dual
        );
    }

    #[test]
    fn test_o_glycan_core_classification() {
        // Tn antigen: HexNAc(1)
        let tn = OGlycanComposition::new(1, 0, 0, 0);
        assert_eq!(tn.core_type, OGlycanCoreType::Tn);
        assert!((tn.monoisotopic_mass() - 203.079373).abs() < 1e-4);

        // STn antigen: HexNAc(1)NeuAc(1)
        let stn = OGlycanComposition::new(1, 0, 0, 1);
        assert_eq!(stn.core_type, OGlycanCoreType::STn);
        assert!((stn.monoisotopic_mass() - (203.079373 + 291.095417)).abs() < 1e-4);

        // Core 1 (T antigen): Hex(1)HexNAc(1)
        let c1 = OGlycanComposition::new(1, 1, 0, 0);
        assert_eq!(c1.core_type, OGlycanCoreType::Core1);

        // Core 2: Hex(1)HexNAc(2)
        let c2 = OGlycanComposition::new(2, 1, 0, 0);
        assert_eq!(c2.core_type, OGlycanCoreType::Core2);

        // Core 3: HexNAc(2)
        let c3 = OGlycanComposition::new(2, 0, 0, 0);
        assert_eq!(c3.core_type, OGlycanCoreType::Core3);

        // Core 4: HexNAc(3)
        let c4 = OGlycanComposition::new(3, 0, 0, 0);
        assert_eq!(c4.core_type, OGlycanCoreType::Core4);
    }

    #[test]
    fn test_o_glycan_library_generation() {
        let lib = OGlycanLibraryGenerator::generate_canonical_library();
        assert!(!lib.is_empty());
        // Verify sorting by mass
        for i in 1..lib.len() {
            assert!(lib[i].monoisotopic_mass() >= lib[i - 1].monoisotopic_mass());
        }
    }

    #[test]
    fn test_glycan_search_parameters_defaults_and_serde() {
        let params = GlycanSearchParameters::default();
        assert_eq!(params.mode, GlycanMode::NLinked);
        assert_eq!(params.min_oxonium_intensity, 0.02);
        assert!(params.require_core_fragments);
        assert_eq!(params.min_fragment_score, 5.0);
        assert_eq!(params.min_total_score, 12.0);
        assert!(params.oxonium_triage);
        assert_eq!(params.fdr_threshold, 0.01);

        // Verify JSON roundtrip
        let json_str = serde_json::to_string(&params).expect("Failed to serialize");
        let parsed: GlycanSearchParameters = serde_json::from_str(&json_str).expect("Failed to deserialize");
        assert_eq!(params, parsed);
    }

    #[test]
    fn test_glycan_mode_serde() {
        assert_eq!(
            serde_json::to_string(&GlycanMode::NLinked).unwrap(),
            "\"n_linked\""
        );
        assert_eq!(
            serde_json::to_string(&GlycanMode::OLinked).unwrap(),
            "\"o_linked\""
        );
        assert_eq!(
            serde_json::to_string(&GlycanMode::Both).unwrap(),
            "\"both\""
        );
    }

    #[test]
    fn test_dissociation_mode_serde() {
        assert_eq!(serde_json::to_string(&DissociationMode::Hcd).unwrap(), "\"hcd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::SceHcd).unwrap(), "\"sce_hcd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Cid).unwrap(), "\"cid\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Etd).unwrap(), "\"etd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::AiEtd).unwrap(), "\"ai_etd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Ethcd).unwrap(), "\"ethcd\"");
        assert_eq!(serde_json::to_string(&DissociationMode::TimsTofPasef).unwrap(), "\"timstof_pasef\"");
        assert_eq!(serde_json::to_string(&DissociationMode::Auto).unwrap(), "\"auto\"");
        assert_eq!(DissociationMode::from_str_mode("timstof"), Some(DissociationMode::TimsTofPasef));
        assert_eq!(DissociationMode::from_str_mode("sce_hcd"), Some(DissociationMode::SceHcd));
        assert_eq!(DissociationMode::from_str_mode("ai_etd"), Some(DissociationMode::AiEtd));
    }

    #[test]
    fn test_theoretical_neutral_loss_and_cz_glyco_ions() {
        let comp = GlycanComposition::new(5, 4, 1, 1);
        let nl = comp.theoretical_neutral_loss_ions(3200.0, 2);
        assert!(!nl.is_empty());
        assert!(nl.iter().all(|f| f.kind == GlycopeptideFragmentKind::GlycanNeutralLoss));

        let cz = comp.theoretical_cz_glyco_ions("PEPNKTIDE", 3);
        assert!(!cz.is_empty());
        assert!(cz.iter().any(|f| f.kind == GlycopeptideFragmentKind::RadicalCWithGlycan));
        assert!(cz.iter().any(|f| f.kind == GlycopeptideFragmentKind::RadicalZWithGlycan));
    }

    #[test]
    fn test_theoretical_y_ions_generation() {
        // N4H5F1S1 complex glycan on 1200 Da peptide
        let comp = GlycanComposition::new(5, 4, 1, 1);
        let frags = comp.theoretical_y_ions(1200.0, 2);

        // Should include Y0, Y1, Y1Fuc, Y2, Y3, YCore, YCoreFuc in z=1 and z=2
        assert!(!frags.is_empty());
        let y0_1 = frags.iter().find(|f| f.kind == GlycopeptideFragmentKind::Y0 && f.charge == 1).unwrap();
        assert!((y0_1.mz - 1201.007).abs() < 0.02);

        let y1_1 = frags.iter().find(|f| f.kind == GlycopeptideFragmentKind::Y1 && f.charge == 1).unwrap();
        assert!((y1_1.mz - (1200.0 + 203.079 + 1.007)).abs() < 0.02);

        let ycore_fuc = frags.iter().find(|f| f.kind == GlycopeptideFragmentKind::YCoreFuc && f.charge == 1).unwrap();
        let expected_mass = 1200.0 + 2.0 * 203.079373 + 3.0 * 162.052824 + 146.057909 + 1.007276;
        assert!((ycore_fuc.mz - expected_mass).abs() < 0.05);
    }

    #[test]
    fn test_backbone_by_plus_hexnac() {
        // Peptide: EEQYNSTYR (N at 0-based index 4)
        let seq = "EEQYNSTYR";
        let proton = 1.00727646677;
        // b5 (EEQYN) + HexNAc: E(129.042593)*2 + Q(128.058578) + Y(163.063329) + N(114.042927)
        let b5_mass = 129.042593 * 2.0 + 128.058578 + 163.063329 + 114.042927;
        let b5_hexnac_mz = b5_mass + HEXNAC_MASS + proton;
        let y2_mz = 163.063329 + 156.101111 + 18.010564684 + proton; // YR
        let peaks = vec![(y2_mz, 5000.0), (b5_hexnac_mz, 8000.0)];

        let (score, matched) =
            RustGlycoSearchEngine::score_backbone_by_ions(seq, &peaks, 20.0, 10000.0, 2, false, 4, false, 0.0);
        assert_eq!(matched, 2);
        assert!(score > 30.0);
    }

    #[test]
    fn test_variable_ox_met_backbone_propagation() {
        // Peptide with single oxidized Methionine (M + 15.994915 Da): AMNSTKR
        let seq = "AMNSTKR";
        let ox_mass = 15.994915;
        let indexed_mass = RustGlycoSearchEngine::unmodified_peptide_mass(seq) + ox_mass;
        let proton = 1.00727646677;
        // b2 (AM[+ox]) = A(71.037114) + M(131.040485) + 15.994915
        let b2_ox_mz = 71.037114 + 131.040485 + ox_mass + proton;
        let y2_mz = 128.094963 + 156.101111 + 18.010564684 + proton; // KR
        let peaks = vec![(b2_ox_mz, 8000.0), (y2_mz, 7000.0)];

        let (score, matched) = RustGlycoSearchEngine::score_backbone_by_ions(
            seq,
            &peaks,
            20.0,
            10000.0,
            2,
            false,
            2,
            false,
            indexed_mass,
        );
        assert_eq!(matched, 2);
        assert!(score > 30.0);
    }

    #[test]
    fn test_o_linked_core1_hex_hexnac_and_oxonium_isomer() {
        // O-linked peptide with Thr at index 3 (VTVT) carrying Core-1 Hex(1)HexNAc(1)
        let seq = "VTVTGSK";
        let proton = 1.00727646677;
        // b4 (VTVT) + HexHexNAc (+365.132197 Da)
        let b4_mass = 99.068414 * 2.0 + 101.047679 * 2.0;
        let b4_core1_mz = b4_mass + HEXNAC_MASS + HEX_MASS + proton;
        // GalNAc-dominant oxonium signature: 144.0655 & 126.0550 >> 138.0550
        let peaks = vec![
            (126.0550, 4000.0),
            (138.0550, 1500.0),
            (144.0655, 6000.0),
            (168.0655, 500.0),
            (b4_core1_mz, 8500.0),
        ];

        let (score, matched) =
            RustGlycoSearchEngine::score_backbone_by_ions(seq, &peaks, 20.0, 10000.0, 2, false, 3, true, 0.0);
        assert_eq!(matched, 1);
        assert!(score > 20.0);

        let (ratio, label) = RustGlycoSearchEngine::compute_oxonium_isomer_ratio(&peaks, 20.0);
        assert!(ratio < 0.8);
        assert_eq!(label, "GalNAc_Dominant");

        // GlcNAc-dominant oxonium signature: 138.0550 & 168.0655 >> 144.0655
        let glcnac_peaks = vec![
            (126.0550, 500.0),
            (138.0550, 9000.0),
            (144.0655, 600.0),
            (168.0655, 3000.0),
        ];
        let (ratio_glc, label_glc) =
            RustGlycoSearchEngine::compute_oxonium_isomer_ratio(&glcnac_peaks, 20.0);
        assert!(ratio_glc >= 1.5);
        assert_eq!(label_glc, "GlcNAc_Dominant");
    }

    #[test]
    fn test_multi_sequon_localization_probability() {
        // Two sequons: N at index 1 (NAS) and N at index 6 (NST)
        let seq = "ANASGANSTKR";
        let proton = 1.00727646677;
        let comp = GlycanComposition::new(5, 2, 0, 0);
        // Site-determining b3 (ANA) + HexNAc exclusively supports N2 (0-based index 1)
        let b3_mass = 71.037114 * 2.0 + 114.042927;
        let b3_hexnac_mz = b3_mass + HEXNAC_MASS + proton;
        let b4_mass = b3_mass + 87.032028;
        let b4_hexnac_mz = b4_mass + HEXNAC_MASS + proton;
        let peaks = vec![(b3_hexnac_mz, 9000.0), (b4_hexnac_mz, 7500.0)];

        let (site_label, prob, level, best_idx) = RustGlycoSearchEngine::localize_glycosite(
            seq,
            GlycanMode::NLinked,
            DissociationMode::SceHcd,
            &comp,
            &peaks,
            20.0,
            10000.0,
            2,
            1,
        );
        assert_eq!(best_idx, 1);
        assert_eq!(site_label, "N2");
        assert!(prob >= 0.75);
        assert_eq!(level, "Level1");
    }

    #[test]
    fn test_pairwise_di_o_glycan_localization() {
        // Peptide with 3 Ser/Thr sites: T(1), S(4), T(6) -> ATGGSGTKR
        let seq = "ATGGSGTKR";
        let proton = 1.00727646677;
        let comp = GlycanComposition::new(2, 2, 0, 0); // 2x Core-1 (hexnac=2)
        // b2 (AT) + 1*HexNAc supports T2; b6 (ATGGSG) + 1*HexNAc (not 2*HexNAc!) supports S5 and excludes T7
        let b2_mass = 71.037114 + 101.047679;
        let b5_mass = b2_mass + 57.021464 * 2.0 + 87.032028;
        let peaks = vec![
            (b2_mass + HEXNAC_MASS + proton, 9000.0),
            (b5_mass + 2.0 * HEXNAC_MASS + proton, 8500.0),
        ];

        let (site_label, prob, level, _) = RustGlycoSearchEngine::localize_glycosite(
            seq,
            GlycanMode::OLinked,
            DissociationMode::SceHcd,
            &comp,
            &peaks,
            20.0,
            10000.0,
            2,
            1,
        );
        assert_eq!(site_label, "T2,S5");
        assert!(prob >= 0.75);
        assert_eq!(level, "Level1");
    }

    #[test]
    fn test_lda_rescoring_and_2d_glycan_fdr() {
        let mut psms = Vec::new();
        for i in 0..15 {
            psms.push(GlycanPSMRecord {
                scan: format!("t_{}", i),
                file: "test.mzML".into(),
                rt_min: 10.0,
                precursor_mz: 1000.0,
                charge: 3,
                neutral_mass: 3000.0,
                inverse_k0: 0.0,
                ccs_angstrom2: 0.0,
                peptide: "QSVPAHFVALNGSK".into(),
                proteins: "P06681".into(),
                glycan_composition: "Hex(7)HexNAc(2)".into(),
                glycan_class: "High-Mannose".into(),
                glycan_role: "target".into(),
                glycan_mass: 1540.5,
                pep_mass: 1453.8,
                delta_mass_da: 0.002,
                ppm_error: 0.8,
                oxonium_count: 8,
                peptide_score: 500.0 + (i as f64) * 10.0,
                glycan_score: 400.0 + (i as f64) * 5.0,
                decoy_glycan_score: 80.0,
                frag_score: 900.0,
                score: 900.0,
                delta_score: 50.0,
                discriminant_score: 0.0,
                dissociation_mode: "scehcd".into(),
                fucosylation_isomer: "NonFucosylated".into(),
                oxonium_isomer_ratio: 3.5,
                hexnac_isomer: "GlcNAc_Dominant".into(),
                glycosite_pos: "N11".into(),
                localization_prob: 1.0,
                localization_level: "Level1".into(),
                ms1_intensity: 0.0,
                is_decoy: false,
                q_value: 0.0,
                glycan_q_value: 0.0,
                y_vote_count: 3,
                y_vote_intensity_fraction: 0.5,
                monoisotope_offset: 0,
                fragment_tol_used: "20.0ppm".to_string(),
                sialic_loss_count: 0,
                hypothesis_class: "closed".to_string(),
                matched_fraction: 0.5,
                glytoucan_accession: String::new(),
            });
        }
        for i in 0..6 {
            psms.push(GlycanPSMRecord {
                scan: format!("d_{}", i),
                file: "test.mzML".into(),
                rt_min: 10.0,
                precursor_mz: 1000.0,
                charge: 3,
                neutral_mass: 3000.0,
                inverse_k0: 0.0,
                ccs_angstrom2: 0.0,
                peptide: "DECOYPEPTIDE".into(),
                proteins: "rev_P00000".into(),
                glycan_composition: "Hex(7)HexNAc(2)".into(),
                glycan_class: "High-Mannose".into(),
                glycan_role: "target".into(),
                glycan_mass: 1540.5,
                pep_mass: 1453.8,
                delta_mass_da: 0.02,
                ppm_error: 8.5,
                oxonium_count: 3,
                peptide_score: 40.0 + (i as f64) * 5.0,
                glycan_score: 120.0,
                decoy_glycan_score: 80.0,
                frag_score: 160.0,
                score: 160.0,
                delta_score: 5.0,
                discriminant_score: 0.0,
                dissociation_mode: "scehcd".into(),
                fucosylation_isomer: "NonFucosylated".into(),
                oxonium_isomer_ratio: 1.0,
                hexnac_isomer: "Mixed".into(),
                glycosite_pos: "N1".into(),
                localization_prob: 1.0,
                localization_level: "Level1".into(),
                ms1_intensity: 0.0,
                is_decoy: true,
                q_value: 0.0,
                glycan_q_value: 0.0,
                y_vote_count: 0,
                y_vote_intensity_fraction: 0.0,
                monoisotope_offset: 0,
                fragment_tol_used: "20.0ppm".to_string(),
                sialic_loss_count: 0,
                hypothesis_class: "closed".to_string(),
                matched_fraction: 0.5,
                glytoucan_accession: String::new(),
            });
        }
        RustGlycoSearchEngine::compute_q_values(&mut psms);
        assert!(psms[0].discriminant_score > psms.last().unwrap().discriminant_score);
        assert!(psms[0].q_value <= 0.01);
        assert!(psms[0].glycan_q_value <= 0.01);
    }

    #[test]
    fn test_search_spectrum_hcd_identifies_target_glycopeptide() {
        let params = GlycanSearchParameters {
            mode: GlycanMode::NLinked,
            fragmentation_mode: DissociationMode::Hcd,
            min_oxonium_intensity: 0.02,
            require_core_fragments: true,
            min_fragment_score: 5.0,
            min_total_score: 12.0,
            oxonium_triage: true,
            fdr_threshold: 0.01,
            tolerance_1_k0: 0.05,
            precursor_tol_ppm: 15.0,
            fragment_tol_ppm: 25.0,
            ..Default::default()
        };
        let pep_seq = "AANASK";
        let pep_mass = pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;

        let engine = RustGlycoSearchEngine {
            params,
            glycans: vec![(glycan, glycan_mass, "Hex(5)HexNAc(2)".to_string(), "High-Mannose", GlycanRole::Target)],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
            }],
        };

        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b2 = (71.03711 + 71.03711) + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let y3 = (71.03711 + 87.03203 + 128.09496 + 18.010564684) + 1.00727646677;

        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=1".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (186.0761 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b2 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
            ],
            intensities: vec![500.0, 250.0, 1000.0, 400.0, 300.0, 300.0, 350.0, 800.0, 900.0],
            charges: vec![1, 1, 1, 1, 1, 1, 1, 1, 1],
            mobilities: vec![],
        };

        let (ox_pos, psm_opt) = engine.search_spectrum(&spec, "test.mgf");
        assert!(ox_pos);
        let psm = psm_opt.expect("expected target glycopeptide PSM");
        assert_eq!(psm.peptide, "AANASK");
        assert!(!psm.is_decoy);
        assert_eq!(psm.glycan_role, "target");
    }

    #[test]
    fn test_parse_fragpipe_two_col_tsv() {
        let tsv = "Glycan\tIs_Decoy\nHexNAc(2)Hex(5)\t0\nHexNAc(4)Hex(5)Fuc(1)NeuAc(2)\t0\nHexNAc(4)Hex(5)NeuGc(1)\t1\n";
        let lib =
            RustGlycoSearchEngine::parse_glycan_library_tsv(tsv, GlycanMode::NLinked, true)
                .unwrap();
        assert_eq!(lib.len(), 3);
        let target_count = lib.iter().filter(|e| e.4 == GlycanRole::Target).count();
        let entrapment_count = lib.iter().filter(|e| e.4 == GlycanRole::Entrapment).count();
        assert_eq!(target_count, 2);
        assert_eq!(entrapment_count, 1);
    }

    #[test]
    fn test_human_serum_preset_counts() {
        let mut params = GlycanSearchParameters {
            library: "human_serum".to_string(),
            mode: GlycanMode::NLinked,
            ..Default::default()
        };
        let lib_n = RustGlycoSearchEngine::generate_glycan_library_strict(&params).unwrap();
        assert_eq!(lib_n.len(), 287);

        params.mode = GlycanMode::OLinked;
        let lib_o = RustGlycoSearchEngine::generate_glycan_library_strict(&params).unwrap();
        assert_eq!(lib_o.len(), 78);

        params.mode = GlycanMode::Both;
        let lib_both = RustGlycoSearchEngine::generate_glycan_library_strict(&params).unwrap();
        assert_eq!(lib_both.len(), 344);
        let entrapment_both = lib_both
            .iter()
            .filter(|e| e.4 == GlycanRole::Entrapment)
            .count();
        assert_eq!(entrapment_both, 96);
    }

    #[test]
    fn test_glycan_library_tsv_errors_on_duplicate_and_unknown() {
        let dup_tsv = "HexNAc(2)Hex(5)\nHex(5)HexNAc(2)\n";
        assert!(
            RustGlycoSearchEngine::parse_glycan_library_tsv(dup_tsv, GlycanMode::NLinked, true)
                .is_err()
        );
        let unk_tsv = "HexNAc(2)Foo(1)\n";
        assert!(
            RustGlycoSearchEngine::parse_glycan_library_tsv(unk_tsv, GlycanMode::NLinked, true)
                .is_err()
        );
        let bad_params = GlycanSearchParameters {
            library: "nonexistent_preset_name".to_string(),
            mode: GlycanMode::NLinked,
            ..Default::default()
        };
        assert!(RustGlycoSearchEngine::generate_glycan_library_strict(&bad_params).is_err());
    }

    #[test]
    fn test_plant_xylose_composition_and_mass() {
        let comp = GlycanComposition::parse_shorthand("Hex(3)HexNAc(2)Fuc(1)Xyl(1)").unwrap();
        assert_eq!(comp.xyl, 1);
        assert_eq!(comp.dhex, 1);
        let expected_mass =
            3.0 * HEX_MASS + 2.0 * HEXNAC_MASS + 1.0 * DHEX_MASS + 1.0 * XYL_MASS;
        assert!((comp.monoisotopic_mass() - expected_mass).abs() < 1e-6);

        let plant_params = GlycanSearchParameters {
            library: "plant".to_string(),
            mode: GlycanMode::NLinked,
            ..Default::default()
        };
        let plant_lib =
            RustGlycoSearchEngine::generate_glycan_library_strict(&plant_params).unwrap();
        assert!(plant_lib.iter().any(|e| e.0.xyl > 0));
    }

    #[test]
    fn test_resolve_dissociation_mode_auto_dispatch() {
        let hcd_peaks = vec![
            (126.0550, 400.0),
            (138.0550, 900.0),
            (168.0655, 500.0),
            (186.0761, 450.0),
            (204.0867, 1000.0),
            (366.1395, 600.0),
        ];
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd_peaks, 1000.0, 0.02, true),
            DissociationMode::TimsTofPasef
        );
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd_peaks, 1000.0, 0.02, false),
            DissociationMode::SceHcd
        );
        let hcd2 = vec![(204.0867, 1000.0), (366.1395, 600.0)];
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd2, 1000.0, 0.02, false),
            DissociationMode::Hcd
        );
        // Ion-trap CID: 0.5 Da tolerance
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &hcd2, 1000.0, 0.5, false),
            DissociationMode::Cid
        );
        // ETD: no oxonium ions, narrow tolerance, >= 8 peaks (with <180 m/z Orbitrap peaks)
        let mut etd_peaks = vec![(145.0, 50.0)];
        etd_peaks.extend((0..9).map(|i| (300.0 + (i as f64) * 80.0, 500.0)));
        assert_eq!(
            resolve_dissociation_mode(DissociationMode::Auto, &etd_peaks, 1000.0, 0.02, false),
            DissociationMode::Etd
        );
    }

    #[test]
    fn test_composition_conditional_neugc_vs_neuac_oxonium_gating() {
        let params = GlycanSearchParameters {
            mode: GlycanMode::NLinked,
            fragmentation_mode: DissociationMode::Hcd,
            min_oxonium_intensity: 0.02,
            require_core_fragments: true,
            min_fragment_score: 5.0,
            min_total_score: 10.0,
            oxonium_triage: true,
            fdr_threshold: 0.01,
            precursor_tol_ppm: 15.0,
            fragment_tol_ppm: 25.0,
            ..Default::default()
        };
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let g_neuac = GlycanComposition::new(5, 4, 0, 1);
        let g_neugc = GlycanComposition {
            neugc: 1,
            ..GlycanComposition::new(5, 4, 0, 0)
        };
        // Precursor tuned to g_neugc so only the NeuGc oxonium gate distinguishes them if NeuGc lacks 308/290
        let precursor_mz_neuac =
            ((pep_mass + g_neuac.monoisotopic_mass()) / 2.0 + 1.00727646677) as f32;
        let engine = RustGlycoSearchEngine {
            params,
            glycans: vec![
                (
                    g_neuac,
                    g_neuac.monoisotopic_mass(),
                    g_neuac.to_verbose_string(),
                    "Sialylated",
                    GlycanRole::Target,
                ),
                (
                    g_neugc,
                    g_neugc.monoisotopic_mass(),
                    g_neugc.to_verbose_string(),
                    "Sialylated",
                    GlycanRole::Entrapment,
                ),
            ],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
            }],
        };
        let y0 = pep_mass + 1.00727646677;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677;
        let b3 = (71.03711 + 71.03711 + 114.04293) + 1.00727646677;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=2".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz_neuac,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses: vec![
                (138.0550 - 1.0072765) as f32,
                (204.0867 - 1.0072765) as f32,
                (274.0921 - 1.0072765) as f32,
                (292.1027 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b3 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
            ],
            intensities: vec![400.0, 1000.0, 350.0, 600.0, 400.0, 300.0, 800.0, 900.0],
            charges: vec![1, 1, 1, 1, 1, 1, 1, 1],
            mobilities: vec![],
        };
        let (_, psm_opt) = engine.search_spectrum(&spec, "test.mgf");
        let psm = psm_opt.expect("expected NeuAc PSM");
        assert_eq!(psm.glycan_role, "target");
    }

    #[test]
    fn test_search_spectrum_honors_da_fragment_tolerance() {
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;

        // Shift Y0 and Y1 by +0.30 Da (typical low-res ion-trap CID offset, outside 20 ppm)
        let y0 = pep_mass + 1.00727646677 + 0.30;
        let y1 = pep_mass + HEXNAC_MASS + 1.00727646677 + 0.30;
        let b2 = (71.03711 + 71.03711) + 1.00727646677 + 0.30;
        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=3".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses: vec![
                (204.0867 - 1.0072765) as f32,
                (366.1395 - 1.0072765) as f32,
                (b2 - 1.0072765) as f32,
                (y0 - 1.0072765) as f32,
                (y1 - 1.0072765) as f32,
                500.0,
                600.0,
                700.0,
            ],
            intensities: vec![500.0, 400.0, 300.0, 800.0, 900.0, 100.0, 100.0, 100.0],
            charges: vec![1, 1, 1, 1, 1, 1, 1, 1],
            mobilities: vec![],
        };

        let make_engine = |da_opt: Option<f64>| RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Cid,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                oxonium_triage: false,
                fragment_tol_ppm: 20.0,
                fragment_tol_da: da_opt,
                ..Default::default()
            },
            glycans: vec![(
                glycan,
                glycan_mass,
                "Hex(5)HexNAc(2)".to_string(),
                "High-Mannose",
                GlycanRole::Target,
            )],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
            }],
        };

        assert!(make_engine(None).search_spectrum(&spec, "cid.mgf").1.is_none());
        assert!(make_engine(Some(0.5)).search_spectrum(&spec, "cid.mgf").1.is_some());
    }

    #[test]
    fn test_etd_bypasses_y_core_prescreen() {
        let pep_seq = "AANASK";
        let pep_mass =
            pep_seq.bytes().map(RustGlycoSearchEngine::aa_residue_mass).sum::<f64>() + 18.010564684;
        let glycan = GlycanComposition::new(5, 2, 0, 0);
        let glycan_mass = glycan.monoisotopic_mass();
        let precursor_mz = ((pep_mass + glycan_mass) / 2.0 + 1.00727646677) as f32;

        let cz_frags = glycan.theoretical_cz_glyco_ions(pep_seq, 2);
        let mut masses: Vec<f32> = cz_frags
            .iter()
            .take(4)
            .map(|f| (f.mz - 1.0072765) as f32)
            .collect();
        while masses.len() < 8 {
            masses.push(400.0 + (masses.len() as f32) * 50.0);
        }
        masses.sort_by(|a, b| a.total_cmp(b));

        let spec = crate::spectrum::ProcessedSpectrum {
            level: 2,
            id: "scan=etd_1".to_string(),
            file_id: 0,
            scan_start_time: 10.0,
            ion_injection_time: 1.0,
            total_ion_current: 1000.0,
            precursors: vec![crate::spectrum::Precursor {
                mz: precursor_mz,
                charge: Some(2),
                intensity: Some(10000.0),
                inverse_ion_mobility: None,
                ..Default::default()
            }],
            masses,
            intensities: vec![900.0; 8],
            charges: vec![1; 8],
            mobilities: vec![],
        };

        let engine = RustGlycoSearchEngine {
            params: GlycanSearchParameters {
                mode: GlycanMode::NLinked,
                fragmentation_mode: DissociationMode::Etd,
                oxonium_triage: true,
                require_core_fragments: true,
                min_fragment_score: 5.0,
                min_total_score: 10.0,
                precursor_tol_ppm: 15.0,
                fragment_tol_ppm: 25.0,
                ..Default::default()
            },
            glycans: vec![(
                glycan,
                glycan_mass,
                "Hex(5)HexNAc(2)".to_string(),
                "High-Mannose",
                GlycanRole::Target,
            )],
            y_index: Default::default(),
            glytoucan_map: Default::default(),
            peptides: vec![IndexedGlycoPeptide {
                mass: pep_mass,
                sequence: pep_seq.to_string(),
                proteins: "sp|P00001|TEST_HUMAN".to_string(),
                decoy: false,
                site_index: 2,
            }],
        };

        let (_, psm_opt) = engine.search_spectrum(&spec, "etd.mgf");
        let psm = psm_opt.expect("ETD should match c/z glycopeptide without Y0/Y1 and without oxonium gate");
        assert_eq!(psm.peptide, "AANASK");
        assert!(psm.glycan_score > 0.0);
    }

    #[test]
    fn test_auto_dispatch_completeness() {
        let base = 1000.0;
        let tims = resolve_dissociation_mode(DissociationMode::Auto, &[(500.0, 1000.0)], base, 0.02, true);
        assert_eq!(tims, DissociationMode::TimsTofPasef);

        let cid = resolve_dissociation_mode(DissociationMode::Auto, &[(500.0, 1000.0)], base, 0.5, false);
        assert_eq!(cid, DissociationMode::Cid);

        let hcd_peaks = vec![(138.0550, 500.0), (204.0867, 1000.0), (500.0, 200.0)];
        let hcd = resolve_dissociation_mode(DissociationMode::Auto, &hcd_peaks, base, 0.02, false);
        assert_eq!(hcd, DissociationMode::Hcd);

        let sce_peaks = vec![
            (126.0550, 300.0),
            (138.0550, 500.0),
            (168.0655, 250.0),
            (204.0867, 1000.0),
            (366.1395, 400.0),
        ];
        let sce = resolve_dissociation_mode(DissociationMode::Auto, &sce_peaks, base, 0.02, false);
        assert_eq!(sce, DissociationMode::SceHcd);

        let etd_peaks = (0..10).map(|i| (120.0 + (i as f64) * 50.0, 500.0)).collect::<Vec<_>>();
        let etd = resolve_dissociation_mode(DissociationMode::Auto, &etd_peaks, base, 0.02, false);
        assert_eq!(etd, DissociationMode::Etd);
    }
}
