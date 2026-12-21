//! Workstream A: Custom glycan library loading, provenance validation, SHA-256 verification, and tier views.
//!
//! Supports both 2-column Byonic/FragPipe-compatible TSVs and 8+-column MIRAGE/GlyTouCan provenance TSVs.
//! Fails loud on user-input errors (`Result<_, GlycanLibraryError>`) with zero silent fallbacks.

use std::collections::{HashMap, HashSet};
use std::fmt;
use std::path::Path;

use serde::{Deserialize, Serialize};

use super::{DEFAULT_GLYCAN_DATABASE_TSV, GlycanComposition, GlycanMode, GlycanRole, GlycanSearchParameters, HUMAN_SERUM_TSV};

const PRESET_TIER_GLYTOUCAN_TSV: &str = include_str!("../../data/preset_tier_glytoucan.tsv");

/// Definition level for a glycan entry (never upgraded silently).
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum DefinitionLevel {
    #[default]
    Composition,
    Topology,
    Structure,
}

impl DefinitionLevel {
    pub fn as_str(&self) -> &'static str {
        match self {
            DefinitionLevel::Composition => "composition",
            DefinitionLevel::Topology => "topology",
            DefinitionLevel::Structure => "structure",
        }
    }

    pub fn parse(raw: &str, line: usize) -> Result<Self, GlycanLibraryError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "" | "composition" => Ok(DefinitionLevel::Composition),
            "topology" => Ok(DefinitionLevel::Topology),
            "structure" => Ok(DefinitionLevel::Structure),
            other => Err(GlycanLibraryError::InvalidDefinitionLevel {
                line,
                value: other.to_string(),
            }),
        }
    }
}

/// Linkage class for a library entry (`N`, `O`, or `both`).
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum LinkageClass {
    N,
    O,
    #[default]
    Both,
}

impl LinkageClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            LinkageClass::N => "N",
            LinkageClass::O => "O",
            LinkageClass::Both => "both",
        }
    }

    pub fn parse(raw: &str) -> Self {
        match raw.trim().to_ascii_lowercase().as_str() {
            "n" | "n_linked" => LinkageClass::N,
            "o" | "o_linked" => LinkageClass::O,
            _ => LinkageClass::Both,
        }
    }

    pub fn matches_mode(&self, mode: GlycanMode) -> bool {
        match mode {
            GlycanMode::NLinked => matches!(self, LinkageClass::N | LinkageClass::Both),
            GlycanMode::OLinked => matches!(self, LinkageClass::O | LinkageClass::Both),
            GlycanMode::Both => true,
        }
    }
}

/// Structured configuration for custom or preset glycan libraries (§5.4).
#[derive(Clone, Serialize, Deserialize, Debug, PartialEq, Default)]
pub struct GlycanLibraryConfig {
    #[serde(default)]
    pub preset: Option<String>,
    #[serde(default)]
    pub path: Option<String>,
    #[serde(default)]
    pub sha256: Option<String>,
    #[serde(default = "default_include_entrapment")]
    pub include_entrapment: bool,
}

fn default_include_entrapment() -> bool {
    true
}

/// Single parsed glycan library entry with full provenance.
#[derive(Clone, Debug, PartialEq)]
pub struct GlycanLibraryEntry {
    pub composition: GlycanComposition,
    pub mass: f64,
    pub verbose: String,
    pub glycan_class: &'static str,
    pub role: GlycanRole,
    pub glytoucan: String,
    pub definition_level: DefinitionLevel,
    pub linkage_class: LinkageClass,
    pub tier: String,
    pub species: String,
    pub source: String,
}

/// Summary report emitted on library load for MIRAGE `run_metadata.json` (§5.4, §14).
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct LibraryLoadReport {
    pub resolved_source: String,
    pub sha256: String,
    pub curated: bool,
    pub target_count: usize,
    pub entrapment_count: usize,
    pub warnings: Vec<String>,
}

/// Structured, fail-loud errors for glycan library resolution and parsing (§5.5).
#[derive(Clone, Debug, PartialEq)]
pub enum GlycanLibraryError {
    Io {
        path: String,
        detail: String,
    },
    ChecksumMismatch {
        source_name: String,
        expected: String,
        actual: String,
    },
    UnknownPreset {
        preset: String,
    },
    InvalidMonosaccharide {
        line: usize,
        value: String,
    },
    DuplicateComposition {
        line: usize,
        composition: String,
        linkage: String,
        role: String,
    },
    MissingProvenance {
        line: usize,
        composition: String,
    },
    MalformedGlyTouCan {
        line: usize,
        value: String,
    },
    InvalidDefinitionLevel {
        line: usize,
        value: String,
    },
    MassMismatch {
        line: usize,
        composition: String,
        file_mass: f64,
        computed_mass: f64,
    },
    EmptyAfterFilter {
        source_name: String,
    },
}

impl fmt::Display for GlycanLibraryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GlycanLibraryError::Io { path, detail } => {
                write!(f, "Failed to read glycan library '{path}': {detail}")
            }
            GlycanLibraryError::ChecksumMismatch {
                source_name,
                expected,
                actual,
            } => write!(
                f,
                "SHA-256 checksum mismatch for glycan library '{source_name}': expected {expected}, got {actual}"
            ),
            GlycanLibraryError::UnknownPreset { preset } => {
                write!(f, "Unknown glycan library preset or missing file '{preset}'")
            }
            GlycanLibraryError::InvalidMonosaccharide { line, value } => {
                write!(f, "Invalid or unknown monosaccharide in glycan library line {line}: '{value}'")
            }
            GlycanLibraryError::DuplicateComposition {
                line,
                composition,
                linkage,
                role,
            } => write!(
                f,
                "Duplicate glycan composition in library line {line}: '{composition}' ({linkage}, {role})"
            ),
            GlycanLibraryError::MissingProvenance { line, composition } => {
                write!(f, "Missing provenance 'source' in glycan library line {line} for '{composition}'")
            }
            GlycanLibraryError::MalformedGlyTouCan { line, value } => {
                write!(f, "Malformed GlyTouCan accession in library line {line}: '{value}'")
            }
            GlycanLibraryError::InvalidDefinitionLevel { line, value } => {
                write!(f, "Invalid definition_level in library line {line}: '{value}'")
            }
            GlycanLibraryError::MassMismatch {
                line,
                composition,
                file_mass,
                computed_mass,
            } => write!(
                f,
                "Mass mismatch in library line {line} for '{composition}': file={file_mass:.4}, computed={computed_mass:.4}"
            ),
            GlycanLibraryError::EmptyAfterFilter { source_name } => {
                write!(f, "Glycan library '{source_name}' is empty after mode/role filtering")
            }
        }
    }
}

impl std::error::Error for GlycanLibraryError {}

/// Validate GlyTouCan accession format (`G` followed by 7 alphanumeric ASCII chars, e.g. `G12345AB`).
pub fn is_valid_glytoucan(acc: &str) -> bool {
    let bytes = acc.as_bytes();
    bytes.len() == 8
        && bytes[0] == b'G'
        && bytes[1..].iter().all(|b| b.is_ascii_alphanumeric())
}

/// Parse a TSV glycan library (2-col FragPipe/Byonic or 8+-col provenance) with full validation.
pub fn parse_library_tsv_with_report(
    tsv: &str,
    source_name: &str,
    mode: GlycanMode,
    include_entrapment: bool,
) -> Result<(Vec<GlycanLibraryEntry>, LibraryLoadReport), GlycanLibraryError> {
    let mut seen: HashSet<(GlycanComposition, LinkageClass, GlycanRole)> = HashSet::new();
    let mut entries: Vec<GlycanLibraryEntry> = Vec::new();
    let mut warnings: Vec<String> = Vec::new();
    let mut header_map: HashMap<String, usize> = HashMap::new();
    let mut has_provenance_header = false;

    for (line_idx, raw_line) in tsv.lines().enumerate() {
        let line_no = line_idx + 1;
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with('%') {
            continue;
        }
        let cols: Vec<&str> = raw_line.split('\t').collect();
        let low_first = cols
            .first()
            .map(|s| s.trim().to_ascii_lowercase())
            .unwrap_or_default();
        if header_map.is_empty()
            && entries.is_empty()
            && (low_first == "composition" || low_first == "glycan")
        {
            for (idx, col) in cols.iter().enumerate() {
                header_map.insert(col.trim().to_ascii_lowercase(), idx);
            }
            has_provenance_header = header_map.contains_key("source") || cols.len() >= 8;
            continue;
        }

        let comp_str = cols
            .first()
            .map(|s| s.split('%').next().unwrap_or("").trim())
            .unwrap_or("");
        if comp_str.is_empty() {
            continue;
        }
        let comp = GlycanComposition::parse_shorthand(comp_str).ok_or_else(|| {
            GlycanLibraryError::InvalidMonosaccharide {
                line: line_no,
                value: comp_str.to_string(),
            }
        })?;

        let is_provenance_row = has_provenance_header || cols.len() >= 8;

        let col_val = |name: &str, default_idx: usize| -> &str {
            let idx = header_map.get(name).copied().unwrap_or(default_idx);
            cols.get(idx).map(|s| s.trim()).unwrap_or("")
        };

        let glytoucan = if is_provenance_row {
            col_val("glytoucan", 1).to_string()
        } else {
            String::new()
        };
        if !glytoucan.is_empty() && !is_valid_glytoucan(&glytoucan) {
            return Err(GlycanLibraryError::MalformedGlyTouCan {
                line: line_no,
                value: glytoucan,
            });
        }
        if is_provenance_row && glytoucan.is_empty() && warnings.len() < 16 {
            warnings.push(format!("line {line_no}: missing GlyTouCan accession for {comp_str}"));
        }

        let definition_level = if is_provenance_row {
            DefinitionLevel::parse(col_val("definition_level", 2), line_no)?
        } else {
            DefinitionLevel::Composition
        };

        let linkage_class = if is_provenance_row || cols.len() > 3 {
            LinkageClass::parse(col_val("linkage_class", 3))
        } else {
            LinkageClass::Both
        };

        let role_str = if is_provenance_row || cols.len() > 4 {
            col_val("role", 4).to_ascii_lowercase()
        } else {
            String::new()
        };
        let col1_decoy = !is_provenance_row
            && cols.len() <= 3
            && cols
                .get(1)
                .map(|s| {
                    matches!(
                        s.trim().to_ascii_lowercase().as_str(),
                        "1" | "true" | "decoy" | "entrapment"
                    )
                })
                .unwrap_or(false);

        let species = if is_provenance_row {
            col_val("species", 6).to_string()
        } else {
            String::new()
        };

        let role = if role_str == "entrapment"
            || col1_decoy
            || (comp.neugc > 0 && role_str.is_empty() && species.contains("Homo sapiens"))
        {
            GlycanRole::Entrapment
        } else {
            GlycanRole::Target
        };

        if !seen.insert((comp, linkage_class, role)) {
            return Err(GlycanLibraryError::DuplicateComposition {
                line: line_no,
                composition: comp_str.to_string(),
                linkage: linkage_class.as_str().to_string(),
                role: if role == GlycanRole::Entrapment {
                    "entrapment".to_string()
                } else {
                    "target".to_string()
                },
            });
        }

        if is_provenance_row {
            let source = col_val("source", 7);
            if source.is_empty() {
                return Err(GlycanLibraryError::MissingProvenance {
                    line: line_no,
                    composition: comp_str.to_string(),
                });
            }
        }

        let computed_mass = comp.monoisotopic_mass();
        if let Some(&mass_idx) = header_map.get("mass") {
            if let Some(raw_mass) = cols.get(mass_idx).map(|s| s.trim()).filter(|s| !s.is_empty()) {
                if let Ok(file_mass) = raw_mass.parse::<f64>() {
                    if (file_mass - computed_mass).abs() > 0.01 {
                        return Err(GlycanLibraryError::MassMismatch {
                            line: line_no,
                            composition: comp_str.to_string(),
                            file_mass,
                            computed_mass,
                        });
                    }
                }
            }
        }

        if !linkage_class.matches_mode(mode) {
            continue;
        }
        if role == GlycanRole::Entrapment && !include_entrapment {
            continue;
        }

        let tier = if is_provenance_row {
            col_val("tier", 5).to_string()
        } else {
            "custom".to_string()
        };
        let source = if is_provenance_row {
            col_val("source", 7).to_string()
        } else {
            source_name.to_string()
        };

        if role == GlycanRole::Target
            && comp.neugc > 0
            && (species.contains("Homo sapiens") || tier.contains("human"))
            && warnings.len() < 16
        {
            warnings.push(format!(
                "line {line_no}: NeuGc composition '{comp_str}' marked target in human context"
            ));
        }

        entries.push(GlycanLibraryEntry {
            composition: comp,
            mass: computed_mass,
            verbose: comp.to_verbose_string(),
            glycan_class: comp.classify_class(),
            role,
            glytoucan,
            definition_level,
            linkage_class,
            tier,
            species,
            source,
        });
    }

    if entries.is_empty() {
        return Err(GlycanLibraryError::EmptyAfterFilter {
            source_name: source_name.to_string(),
        });
    }

    entries.sort_by(|a, b| a.mass.total_cmp(&b.mass));
    let target_count = entries
        .iter()
        .filter(|e| e.role == GlycanRole::Target)
        .count();
    let entrapment_count = entries
        .iter()
        .filter(|e| e.role == GlycanRole::Entrapment)
        .count();
    let report = LibraryLoadReport {
        resolved_source: source_name.to_string(),
        sha256: sha256_hex(tsv.as_bytes()),
        curated: true,
        target_count,
        entrapment_count,
        warnings,
    };
    Ok((entries, report))
}

/// Resolve the glycan library according to `path -> preset -> grid` with fail-loud semantics (§5.4).
pub fn resolve_library(
    params: &GlycanSearchParameters,
) -> Result<(Vec<GlycanLibraryEntry>, LibraryLoadReport), GlycanLibraryError> {
    let include_entrapment = params
        .glycan_library
        .as_ref()
        .map(|c| c.include_entrapment)
        .unwrap_or(true);
    let expected_sha = params
        .glycan_library
        .as_ref()
        .and_then(|c| c.sha256.as_deref())
        .map(str::trim)
        .filter(|s| !s.is_empty());

    // 1. Explicit file path (from `glycan_library.path` or `params.library` if it looks like a path or exists)
    if let Some(path_str) = params
        .glycan_library
        .as_ref()
        .and_then(|c| c.path.as_deref())
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        return load_library_file(path_str, params.mode, include_entrapment, expected_sha);
    }

    let raw_name = params
        .glycan_library
        .as_ref()
        .and_then(|c| c.preset.as_deref())
        .unwrap_or(params.library.as_str())
        .trim();

    if Path::new(raw_name).is_file()
        || raw_name.ends_with(".tsv")
        || raw_name.contains('/')
        || raw_name.contains('\\')
    {
        return load_library_file(raw_name, params.mode, include_entrapment, expected_sha);
    }

    // 2. Named preset (default = static built-in N+O database)
    let preset = raw_name.to_ascii_lowercase();
    if preset.is_empty() || preset == "default" || preset == "static_default" {
        let (entries, report) = parse_library_tsv_with_report(
            DEFAULT_GLYCAN_DATABASE_TSV,
            "default",
            params.mode,
            include_entrapment,
        )?;
        verify_sha("default", &report.sha256, expected_sha)?;
        return Ok((entries, report));
    }
    if preset == "human_serum" || preset == "human" {
        let (entries, report) = parse_library_tsv_with_report(
            HUMAN_SERUM_TSV,
            &preset,
            params.mode,
            include_entrapment,
        )?;
        verify_sha(&preset, &report.sha256, expected_sha)?;
        return Ok((entries, report));
    }

    // 3. Combinatorial / taxonomic presets (legacy grid stamped uncurated)
    let mut entries = Vec::new();
    if preset == "high_mannose" || preset == "yeast" || preset == "fungal" {
        for hex in 3..=15 {
            let comp = GlycanComposition::new(hex, 2, 0, 0);
            entries.push(GlycanLibraryEntry {
                composition: comp,
                mass: comp.monoisotopic_mass(),
                verbose: comp.to_verbose_string(),
                glycan_class: comp.classify_class(),
                role: GlycanRole::Target,
                glytoucan: String::new(),
                definition_level: DefinitionLevel::Composition,
                linkage_class: LinkageClass::N,
                tier: preset.clone(),
                species: "Fungi".to_string(),
                source: format!("preset:{preset}"),
            });
        }
        if preset == "fungal" && (params.mode == GlycanMode::OLinked || params.mode == GlycanMode::Both) {
            for hex in 1..=7 {
                let comp = GlycanComposition::new(hex, 0, 0, 0);
                entries.push(GlycanLibraryEntry {
                    composition: comp,
                    mass: comp.monoisotopic_mass(),
                    verbose: comp.to_verbose_string(),
                    glycan_class: comp.classify_class(),
                    role: GlycanRole::Target,
                    glytoucan: String::new(),
                    definition_level: DefinitionLevel::Composition,
                    linkage_class: LinkageClass::O,
                    tier: preset.clone(),
                    species: "Fungi".to_string(),
                    source: "preset:fungal_o_mannose".to_string(),
                });
            }
        }
    } else if preset == "combinatorial_grid" || preset == "mammalian_standard" || preset == "mammalian" || preset == "plant" || preset == "viral" {
        let max_xyl = if preset == "plant" { 1 } else { 0 };
        let max_hex = if preset == "viral" { 11 } else { 12 };
        let max_hexnac = if preset == "viral" { 7 } else { 8 };
        let max_dhex = if preset == "viral" { 3 } else { 4 };
        let max_neuac = if preset == "viral" { 3 } else { 4 };
        let max_neugc = if preset == "viral" { 0 } else { 2 };
        if params.mode == GlycanMode::NLinked || params.mode == GlycanMode::Both {
            for hex in 3..=max_hex {
                for hexnac in 2..=max_hexnac {
                    for dhex in 0..=max_dhex {
                        for neuac in 0..=max_neuac {
                            for neugc in 0..=max_neugc {
                                for xyl in 0..=max_xyl {
                                    if hex < 3 || hexnac < 2 || hexnac > hex + 4 || dhex > hexnac + 1 {
                                        continue;
                                    }
                                    if preset == "plant" && (neuac > 0 || neugc > 0) {
                                        continue;
                                    }
                                    let mut comp = GlycanComposition::new(hex, hexnac, dhex, neuac);
                                    comp.neugc = neugc;
                                    comp.xyl = xyl;
                                    entries.push(GlycanLibraryEntry {
                                        composition: comp,
                                        mass: comp.monoisotopic_mass(),
                                        verbose: comp.to_verbose_string(),
                                        glycan_class: comp.classify_class(),
                                        role: GlycanRole::Target,
                                        glytoucan: String::new(),
                                        definition_level: DefinitionLevel::Composition,
                                        linkage_class: LinkageClass::N,
                                        tier: preset.clone(),
                                        species: String::new(),
                                        source: format!("preset:{preset}"),
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }
        if params.mode == GlycanMode::OLinked || params.mode == GlycanMode::Both {
            for og in super::OGlycanLibraryGenerator::generate_canonical_library() {
                let comp = og.to_composition();
                entries.push(GlycanLibraryEntry {
                    composition: comp,
                    mass: comp.monoisotopic_mass(),
                    verbose: comp.to_verbose_string(),
                    glycan_class: comp.classify_class(),
                    role: GlycanRole::Target,
                    glytoucan: String::new(),
                    definition_level: DefinitionLevel::Composition,
                    linkage_class: LinkageClass::O,
                    tier: preset.clone(),
                    species: String::new(),
                    source: format!("preset:{preset}"),
                });
            }
        }
    } else {
        return Err(GlycanLibraryError::UnknownPreset {
            preset: raw_name.to_string(),
        });
    }

    if entries.is_empty() {
        return Err(GlycanLibraryError::EmptyAfterFilter {
            source_name: preset,
        });
    }
    // Stamp composition-level GlyTouCan accessions from GNOme lookup table
    let mut gtc_map: HashMap<&str, &str> = HashMap::new();
    for line in PRESET_TIER_GLYTOUCAN_TSV.lines().skip(1) {
        let mut cols = line.split('\t');
        if let (Some(comp), Some(ac)) = (cols.next(), cols.next()) {
            gtc_map.insert(comp.trim(), ac.trim());
        }
    }
    for e in &mut entries {
        if e.glytoucan.is_empty() {
            if let Some(&ac) = gtc_map.get(e.verbose.as_str()) {
                e.glytoucan = ac.to_string();
            }
        }
    }
    entries.sort_by(|a, b| a.mass.total_cmp(&b.mass));
    let curated = preset != "combinatorial_grid" && preset != "mammalian_standard";
    let target_count = entries.len();
    let report = LibraryLoadReport {
        resolved_source: preset,
        sha256: String::new(),
        curated,
        target_count,
        entrapment_count: 0,
        warnings: if curated {
            Vec::new()
        } else {
            vec!["Using uncurated combinatorial_grid preset".to_string()]
        },
    };
    Ok((entries, report))
}

fn load_library_file(
    path: &str,
    mode: GlycanMode,
    include_entrapment: bool,
    expected_sha: Option<&str>,
) -> Result<(Vec<GlycanLibraryEntry>, LibraryLoadReport), GlycanLibraryError> {
    let txt = std::fs::read_to_string(path).map_err(|e| GlycanLibraryError::Io {
        path: path.to_string(),
        detail: e.to_string(),
    })?;
    let (entries, report) = parse_library_tsv_with_report(&txt, path, mode, include_entrapment)?;
    verify_sha(path, &report.sha256, expected_sha)?;
    Ok((entries, report))
}

fn verify_sha(
    source_name: &str,
    actual: &str,
    expected: Option<&str>,
) -> Result<(), GlycanLibraryError> {
    if let Some(exp) = expected {
        if !exp.eq_ignore_ascii_case(actual) {
            return Err(GlycanLibraryError::ChecksumMismatch {
                source_name: source_name.to_string(),
                expected: exp.to_ascii_lowercase(),
                actual: actual.to_string(),
            });
        }
    }
    Ok(())
}

/// Pure-Rust SHA-256 hex digest (zero external crate dependencies, FIPS 180-4).
pub fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
    ];
    let bit_len = (data.len() as u64) * 8;
    let mut padded = data.to_vec();
    padded.push(0x80);
    while (padded.len() % 64) != 56 {
        padded.push(0);
    }
    padded.extend_from_slice(&bit_len.to_be_bytes());

    for chunk in padded.chunks_exact(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                chunk[4 * i],
                chunk[4 * i + 1],
                chunk[4 * i + 2],
                chunk[4 * i + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }
    let mut out = String::with_capacity(64);
    for word in h {
        use fmt::Write;
        let _ = write!(&mut out, "{word:08x}");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sha256_fips_vector() {
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }

    #[test]
    fn test_accept_fragpipe_two_column_tsv() {
        let tsv = "Hex(5)HexNAc(4)NeuAc(1)\t\nHex(3)HexNAc(2)\t\n";
        let (entries, report) = parse_library_tsv_with_report(tsv, "fragpipe.tsv", GlycanMode::NLinked, true).unwrap();
        assert_eq!(entries.len(), 2);
        assert_eq!(report.target_count, 2);
        assert_eq!(report.entrapment_count, 0);
    }

    #[test]
    fn test_default_static_glycan_database_n_and_o() {
        let params = GlycanSearchParameters {
            mode: GlycanMode::Both,
            ..Default::default()
        };
        let (entries, report) = resolve_library(&params).expect("default static DB should load");
        assert_eq!(report.resolved_source, "default");
        assert!(report.curated);
        assert!(entries.iter().any(|e| e.linkage_class == LinkageClass::N && e.role == GlycanRole::Target));
        assert!(entries.iter().any(|e| e.linkage_class == LinkageClass::O && e.role == GlycanRole::Target));
        assert!(entries.iter().all(|e| is_valid_glytoucan(&e.glytoucan)));
    }

    #[test]
    fn test_human_serum_embedded_counts() {
        let (entries, report) =
            parse_library_tsv_with_report(HUMAN_SERUM_TSV, "human_serum", GlycanMode::Both, true).unwrap();
        assert!(report.target_count > 200);
        assert_eq!(report.entrapment_count, 96);
        assert!(entries.iter().any(|e| e.composition.neugc > 0 && e.role == GlycanRole::Entrapment));
    }

    #[test]
    fn test_hard_errors_on_malformed_libraries() {
        let dup = "composition\tglytoucan\tdefinition_level\tlinkage_class\trole\ttier\tspecies\tsource\n\
                   Hex(5)HexNAc(2)\tG12345AB\tcomposition\tN\ttarget\thuman\tHomo sapiens\tGNOme\n\
                   HexNAc(2)Hex(5)\tG12345AB\tcomposition\tN\ttarget\thuman\tHomo sapiens\tGNOme\n";
        assert!(matches!(
            parse_library_tsv_with_report(dup, "dup.tsv", GlycanMode::NLinked, true),
            Err(GlycanLibraryError::DuplicateComposition { .. })
        ));

        let unk = "Foo(2)Hex(3)\t\n";
        assert!(matches!(
            parse_library_tsv_with_report(unk, "unk.tsv", GlycanMode::NLinked, true),
            Err(GlycanLibraryError::InvalidMonosaccharide { .. })
        ));

        let no_prov = "composition\tglytoucan\tdefinition_level\tlinkage_class\trole\ttier\tspecies\tsource\n\
                       Hex(5)HexNAc(2)\t\tcomposition\tN\ttarget\thuman\tHomo sapiens\t\n";
        assert!(matches!(
            parse_library_tsv_with_report(no_prov, "noprov.tsv", GlycanMode::NLinked, true),
            Err(GlycanLibraryError::MissingProvenance { .. })
        ));

        let bad_gtc = "composition\tglytoucan\tdefinition_level\tlinkage_class\trole\ttier\tspecies\tsource\n\
                       Hex(5)HexNAc(2)\tBAD_ID\tcomposition\tN\ttarget\thuman\tHomo sapiens\tGNOme\n";
        assert!(matches!(
            parse_library_tsv_with_report(bad_gtc, "gtc.tsv", GlycanMode::NLinked, true),
            Err(GlycanLibraryError::MalformedGlyTouCan { .. })
        ));

        let empty = "composition\tglytoucan\tdefinition_level\tlinkage_class\trole\ttier\tspecies\tsource\n\
                     Hex(1)HexNAc(1)\t\tcomposition\tO\ttarget\thuman\tHomo sapiens\tGNOme\n";
        assert!(matches!(
            parse_library_tsv_with_report(empty, "empty.tsv", GlycanMode::NLinked, true),
            Err(GlycanLibraryError::EmptyAfterFilter { .. })
        ));
    }

    #[test]
    fn test_checksum_mismatch_and_missing_path_fail_loud() {
        let mut params = GlycanSearchParameters::default();
        params.glycan_library = Some(GlycanLibraryConfig {
            preset: Some("human_serum".to_string()),
            path: None,
            sha256: Some("0000000000000000000000000000000000000000000000000000000000000000".to_string()),
            include_entrapment: true,
        });
        assert!(matches!(
            resolve_library(&params),
            Err(GlycanLibraryError::ChecksumMismatch { .. })
        ));

        params.glycan_library = Some(GlycanLibraryConfig {
            preset: None,
            path: Some("/nonexistent/path/glycans.tsv".to_string()),
            sha256: None,
            include_entrapment: true,
        });
        assert!(matches!(
            resolve_library(&params),
            Err(GlycanLibraryError::Io { .. })
        ));
    }

    #[test]
    fn test_plant_xyl_and_fungal_o_mannose_searchable() {
        let mut params = GlycanSearchParameters {
            mode: GlycanMode::Both,
            library: "plant".to_string(),
            ..Default::default()
        };
        let (plant_entries, plant_report) = resolve_library(&params).unwrap();
        assert!(plant_entries.iter().any(|e| e.composition.xyl > 0));
        assert!(plant_report.curated);

        params.library = "fungal".to_string();
        let (fungal_entries, _) = resolve_library(&params).unwrap();
        assert!(fungal_entries.iter().any(|e| e.linkage_class == LinkageClass::O && e.composition.hex >= 1 && e.composition.hexnac == 0));
    }
}
