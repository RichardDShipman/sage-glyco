# Sage-Glyco: Indexed Intact Glycoproteomics Search Engine

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Richard David Shipman III ([ORCID: 0000-0003-4731-5563](https://orcid.org/0000-0003-4731-5563))  
**AI-Assisted Engineering:** Google Antigravity (`Gemini 4 Hydrogen (Medium)`)  
**Upstream Engine:** [Sage](https://github.com/lazear/sage) (`v0.15.0-beta.2` base `4a051b2`, Lazear, *J. Proteome Res.* 2023, DOI `10.1021/acs.jproteome.3c00486`)

---

## Overview

**Sage-Glyco** (`v0.1.0`) extends the open-source indexed fragment proteomics engine **Sage** to identify intact N- and O-linked glycopeptides across beam-type collisional, resonant, electron-based, and trapped ion mobility mass spectrometry platforms. Engineered using **Google Antigravity** (`Gemini 4 Hydrogen (Medium)`), Sage-Glyco pairs inverted fragment indexing with vectorized precursor mass-offset candidate lookup ($\vec{M}_{\text{target}} = M_{\text{neutral}} - \vec{M}_{\text{glycan}}$), 18-plex oxonium ion triage, and dissociation-specific scoring models.

---

## Core Capabilities

- **Intact N- and O-Linked Glycopeptide Search:** Supports `n_linked`, `o_linked`, and `both` search modes (`GlycanMode`) across a mammalian N-glycan composition library and mucin O-glycan library (Core 1–4, Tn, STn), with consensus sequon (`N-[!P]-[S|T]`) target/decoy symmetry.
- **18-Plex Diagnostic Oxonium Ion Triage:** Filters MS2 spectra prior to candidate scoring using 18 diagnostic carbohydrate oxonium ions ($m/z$ 127.0500, 138.0550, 145.0495, 147.0652, 163.0601, 168.0655, 175.0243, 186.0761, 204.0867, 243.0264, 274.0921, 284.0435, 290.0870, 292.1027, 308.0976, 366.1395, 512.1974, 657.2349).
- **Multi-Dissociation Fragmentation Models:**
  - `hcd` / `sce_hcd`: Intact core $Y$-ion ladder ($Y_0, Y_1, Y_{1+\text{Fuc}}, Y_2, Y_3, Y_{\text{core}}, Y_{\text{core+Fuc}}$), oxonium ions, and $b/y$ peptide backbone fragments.
  - `cid`: Resonant low-energy CID scoring sequential glycosidic neutral losses and trimannosyl $Y$-ladders.
  - `etd` / `ai_etd` / `ethcd`: Radical $c$ and $z^\bullet$ peptide backbone ions retaining the intact glycan moiety for site localization, combined with supplemental HCD $Y_0/Y_1$ and oxonium ions.
  - `timstof_pasef`: 4D trapped ion mobility ($1/K_0$) precursor de-chimerization, Mason-Schamp $\text{N}_2$ collision cross section ($\Omega_{\text{N2}}$) calculation, and stepped collision energy scoring.
  - `auto`: Per-spectrum modality dispatch from $1/K_0$ metadata and oxonium ion density.
- **2D Target-Decoy FDR & LDA:** Standardized linear discriminant analysis combining peptide backbone, glycan Y-ion, and Gaussian precursor mass-accuracy features, with non-isobaric decoy Y-ion shifting (`+11.03632 Da`) and joint peptide/glycan 2D FDR gating (`q_value`, `glycan_q_value`).

---

## Build Instructions

```bash
cargo test --release -j 4
cargo build --release -j 4
```

Compiled binaries are generated at `target/release/sage` and `target/release/sage-glyco`.

---

## Command-Line Usage

```bash
# Stepped-HCD intact N-glycopeptide search
sage-glyco config.json sample.mzML --glycan --fragmentation sce_hcd -o output_dir/

# Hybrid EThcD search for N/O-linked site localization
sage-glyco config.json sample_ethcd.mzML --glycan --fragmentation ethcd -o output_dir/

# Bruker timsTOF-PASEF 4D glycopeptide search with 1/K0 mobility window
sage-glyco config.json sample_timstof.d --glycan --fragmentation timstof_pasef --tolerance-1-k0 0.05 -o output_dir/
```

### Example `config.json`

```json
{
  "database": {
    "fasta": "human_reviewed.fasta",
    "enzyme": { "cleave_at": "KR", "restrict": "P", "missed_cleavages": 2, "min_len": 6, "max_len": 40 },
    "static_mods": { "C": 57.021464 },
    "variable_mods": { "M": [15.994915] },
    "max_variable_mods": 1,
    "generate_decoys": true
  },
  "precursor_tol": { "ppm": [-10.0, 10.0] },
  "fragment_tol": { "ppm": [-20.0, 20.0] },
  "isotope_errors": [-1, 1],
  "deisotope": true,
  "glycan": {
    "mode": "n_linked",
    "fragmentation_mode": "sce_hcd",
    "oxonium_triage": true,
    "min_oxonium_intensity": 0.02,
    "require_core_fragments": true,
    "min_fragment_score": 5.0,
    "min_total_score": 10.0,
    "fdr_threshold": 0.01,
    "tolerance_1_k0": 0.05
  }
}
```

---

## Output Schema (`results.sage_glyco.tsv`)

`sage-glyco` writes `results.sage_glyco.tsv` (tab-delimited, 32 columns) alongside `glycan_composition_summary.csv` and `run_metadata.json`:

- **Spectrum & Precursor:** `scan`, `file`, `rt_min`, `precursor_mz`, `charge`, `neutral_mass`, `inverse_k0`, `ccs_angstrom2`
- **Peptide & Glycan:** `peptide`, `proteins`, `glycan_composition`, `glycan_class`, `glycan_mass`, `pep_mass`, `delta_mass_da`, `ppm_error`
- **Scoring & Localization:** `oxonium_count`, `peptide_score`, `glycan_score`, `frag_score`, `score`, `discriminant_score`, `dissociation_mode`, `fucosylation_isomer`, `oxonium_isomer_ratio`, `hexnac_isomer`, `glycosite_pos`, `localization_prob`, `localization_level`
- **Quantification & 2D FDR:** `ms1_intensity`, `q_value` (peptide-level), `glycan_q_value` (glycan-level)

---

## Limitations

- **Pure ETD (`etd`):** Pure ETD spectra lack low-$m/z$ carbohydrate oxonium ions; set `"oxonium_triage": false` when searching pure ETD peak lists.
- **Ion-Trap CID (`cid`):** Low-resolution ion-trap CID spectra require `"fragment_tol": {"da": [-0.5, 0.5]}` (and `"oxonium_triage": false` if low-$m/z$ cutoff excludes `m/z 204`) rather than `±20 ppm`.
- **Combined N+O Search (`mode: "both"`):** Indexing all Ser/Thr peptides expands the candidate space ~6.6× relative to `n_linked`, increasing runtime proportionally.
- **Glycan Identifiers:** Output reports monosaccharide compositions (`Hex(5)HexNAc(4)...`) and structural classes; GlyTouCan accession mapping is not yet emitted natively.

---

## AI Usage Disclosure

Portions of the Rust glycoproteomics module (`crates/sage/src/glycan.rs`), CLI wiring, documentation, and benchmark scripts were developed with AI-assisted software engineering using **Google Antigravity** (`Gemini 4 Hydrogen (Medium)`). All architecture decisions, parameter choices, unit/integration test validation (`148/148` tests), and benchmark evaluations were reviewed, edited, and verified by the human author (**Richard David Shipman III**).

---

## Branch & Maintenance Model

- `main`: Clean mirror of upstream [`lazear/sage`](https://github.com/lazear/sage) (`4a051b2`).
- `glyco`: Sage-Glyco intact glycoproteomics extensions, maintained as a clean branch above `main`.

---

## Citation

If you use Sage-Glyco, please cite both this repository (see [`CITATION.cff`](CITATION.cff)) and the foundational Sage paper:

```bibtex
@article{Lazear2023Sage,
  author    = {Lazear, Michael R.},
  title     = {Sage: An Open-Source Tool for Fast Proteomics Searching and Quantification at Scale},
  journal   = {Journal of Proteome Research},
  volume    = {22},
  number    = {11},
  pages     = {3652--3659},
  year      = {2023},
  doi       = {10.1021/acs.jproteome.3c00486}
}
```

## License

MIT License — see [`LICENSE`](LICENSE). Preserves upstream Sage copyright (`Copyright (c) 2022 Michael Lazear`) alongside Sage-Glyco extensions (`Copyright (c) 2026 Richard David Shipman III`).
