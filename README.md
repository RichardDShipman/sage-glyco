# Sage-Glyco: Indexed Intact Glycoproteomics Search Engine

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Richard David Shipman III ([ORCID: 0000-0003-4731-5563](https://orcid.org/0000-0003-4731-5563))  
**AI-Assisted Engineering:** Google Antigravity (`Gemini 4 Hydrogen (Medium)`)  
**Upstream Engine:** [Sage](https://github.com/lazear/sage) (`v0.15.0-beta.2` base `4a051b2`, Lazear, *J. Proteome Res.* 2023, DOI `10.1021/acs.jproteome.3c00486`)

---

## Overview

**Sage-Glyco** extends the open-source indexed fragment proteomics engine **Sage** to identify intact N- and O-linked glycopeptides across beam-type collisional (`HCD`/`sceHCD`), resonant (`CID`), electron-based (`ETD`/`AI-ETD`/`EThcD`), and trapped ion mobility (`timsTOF-PASEF`) mass spectrometry platforms. Engineered using **Google Antigravity**, Sage-Glyco pairs inverted fragment indexing with vectorized precursor mass-offset candidate lookup ($\vec{M}_{\text{target}} = M_{\text{neutral}} - \vec{M}_{\text{glycan}}$), 18-plex oxonium ion triage, GlyTouCan-annotated target/entrapment glycan libraries, and dissociation-specific scoring models.

---

## Core Capabilities

- **Static Built-In N+O Glycan Database & Custom Database Support:** Ships with a static, versioned N+O glycan database (`crates/sage/data/default_glycan_database.tsv`: `635` GlyTouCan-annotated compositions covering canonical N-linked, O-linked, and `NeuGc` entrapment decoys) analogous to a proteome FASTA, and allows users to supply any custom static 2-column or 8-column TSV via `--glycan-db <PATH>` or `"glycan": { "database": "<PATH>" }`. Also supports `human_serum` (`344` entries), `plant`, `fungal`, and `viral` presets.
- **18-Plex & Composition-Conditional Oxonium Gating:** Filters MS2 spectra prior to candidate scoring using 18 diagnostic carbohydrate oxonium ions ($m/z$ 127.0500–657.2349) and enforces sialic-acid oxonium consistency (`NeuAc` `292.103`/`274.092` vs. `NeuGc` `308.098`/`290.087`), reducing empirical `NeuGc` entrapment to `0.00%` on human serum/plasma benchmarks.
- **Multi-Dissociation Fragmentation & Analyzer-Aware Tolerance:**
  - `hcd` / `sce_hcd`: Intact core $Y$-ion ladder ($Y_0, Y_1, Y_{1+\text{Fuc}}, Y_2, Y_3, Y_{\text{core}}, Y_{\text{core+Fuc}}$) with $Y_0+Y_1$ co-occurrence bonus, top-10-per-100-Da windowed peak filtering, complementary $b_i + y_{n-i}$ cleavage-pair scoring, and bounded hyperscore factorial weighting.
  - `cid`: Honors absolute `Da` fragment tolerances (e.g., `±0.5 Da` ion-trap CID) with $Y$-ion-anchored neutral-loss scoring and trimannosyl $Y$-ladders.
  - `etd` / `ai_etd` / `ethcd`: Excludes unfragmented/charge-reduced precursors from $c/z^\bullet$ intensity normalization, bypasses $Y_0/Y_1$-only pre-screening when $c/z$ backbone evidence is present, and credits glycan-retaining $c$ and $z^\bullet$ radical ions toward both peptide localization (`localization_prob`, `Level1`–`Level3`) and `glycan_score`.
  - `timstof_pasef`: 4D trapped ion mobility ($1/K_0$) precursor de-chimerization, Mason-Schamp $\text{N}_2$ collision cross section ($\Omega_{\text{N2}}$) calculation, and stepped collision energy scoring.
  - `auto`: Per-spectrum modality dispatch from $1/K_0$ metadata, fragment tolerance / low-mass cutoff, and oxonium ion density.
- **2D Target-Decoy FDR & 2-Pass 7-Feature LDA:** Percolator-style 2-pass standardized Fisher LDA combining total score, peptide/glycan sub-scores, run-calibrated Gaussian precursor mass accuracy (median-centered with adaptive $\sigma$), runner-up `delta_score`, $Y$-complementary vote count, and matched backbone ion fraction, paired with per-scan randomized `+[1, 30) Da` decoy $Y$-ion shifting and joint peptide/glycan 2D FDR gating (`q_value`, `glycan_q_value`).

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
# Stepped-HCD intact N-glycopeptide search (using built-in static N+O glycan database)
sage-glyco config.json sample.mzML --glycan --fragmentation sce_hcd -o output_dir/

# Using a custom static glycan database TSV (analogous to database.fasta)
sage-glyco config.json sample.mzML --glycan --glycan-db custom_glycans.tsv -o output_dir/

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
    "enzyme": { "cleave_at": "KR", "restrict": "P", "missed_cleavages": 2, "min_len": 5, "max_len": 50 },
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
    "library": "default",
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

## Static Glycan Database & Custom Databases

Like a proteome FASTA file, **Sage-Glyco** uses a static, versioned glycan database rather than generating unconstrained combinatorial grids at runtime:

- **Built-In Default (`"library": "default"`):** Embeds `crates/sage/data/default_glycan_database.tsv` (`635` GlyTouCan-annotated compositions: `344` `human_serum` entries + `256` additional `GNOme` N-glycans including high-mannose `Man8`/`Man9` + `35` O-glycans, with `NeuGc` entrapment decoys).
- **Additional Built-In Presets:** `"human_serum"` (`344` entries), `"plant"`, `"fungal"`, and `"viral"`.
- **Custom Static TSV (`--glycan-db <PATH>` or `"database": "<PATH>"`):** Supply any user-curated TSV file. Both **2-column minimal** (`composition`, optional `role`/`decoy` flag) and **8-column MIRAGE/GlyTouCan provenance** (`composition`, `glytoucan`, `definition_level`, `linkage_class`, `role`, `tier`, `species`, `source`) formats are supported, with optional `sha256` checksum verification.

```tsv
composition	glytoucan	definition_level	linkage_class	role	tier	species	source
Hex(8)HexNAc(2)	G49539KN	composition	N	target	default	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(4)NeuAc(2)	G09427KT	composition	N	target	human_serum	Homo sapiens	GNOme_GlyTouCan
```

---

## Output Schema (`results.sage_glyco.tsv`)

`sage-glyco` writes `results.sage_glyco.tsv` (tab-delimited, 41 columns) alongside `glycan_composition_summary.csv` and `run_metadata.json`:

- **Spectrum & Precursor:** `scan`, `file`, `rt_min`, `precursor_mz`, `charge`, `neutral_mass`, `inverse_k0`, `ccs_angstrom2`
- **Peptide & Glycan:** `peptide`, `proteins`, `glycan_composition`, `glytoucan_accession`, `glycan_class`, `glycan_role`, `glycan_mass`, `pep_mass`, `delta_mass_da`, `ppm_error`, `monoisotope_offset`, `sialic_loss_count`
- **Scoring & Localization:** `oxonium_count`, `peptide_score`, `glycan_score`, `frag_score`, `score`, `delta_score`, `discriminant_score`, `dissociation_mode`, `fucosylation_isomer`, `oxonium_isomer_ratio`, `hexnac_isomer`, `glycosite_pos`, `localization_prob`, `localization_level`, `y_vote_count`, `fragment_tol_used`, `hypothesis_class`, `definition_level`
- **Quantification & 2D FDR:** `ms1_intensity`, `q_value` (peptide-level), `glycan_q_value` (glycan-level)

---

## Limitations

- **Pure ETD (`etd`):** Pure ETD spectra lack low-$m/z$ carbohydrate oxonium ions; set `"oxonium_triage": false` when searching pure ETD peak lists.
- **Ion-Trap CID (`cid`):** Low-resolution ion-trap CID spectra require `"fragment_tol": {"da": [-0.5, 0.5]}` (and `"oxonium_triage": false` if low-$m/z$ cutoff excludes `m/z 204`) rather than `±20 ppm`.
- **Combined N+O Search (`mode: "both"`):** Indexing all Ser/Thr peptides expands the candidate space ~6.6× relative to `n_linked`, increasing runtime proportionally.
- **Glycan Identifiers:** Output reports monosaccharide compositions (`Hex(5)HexNAc(4)...`), composition-level GlyTouCan accessions (`G[0-9]{5}[A-Z]{2}`), structural classes, and `definition_level` (`composition`/`topology`/`structure`); linkage-level topology/structure resolution requires orthogonal exoglycosidase or MSn evidence.

---

## AI Usage Disclosure

Portions of the Rust glycoproteomics module (`crates/sage/src/glycan.rs` and `crates/sage/src/glycan/`), CLI wiring, documentation, and benchmark scripts were developed with AI-assisted software engineering using **Google Antigravity**. All architecture decisions, parameter choices, unit/integration test validation (`168/168` tests), and benchmark evaluations were reviewed, edited, and verified by the human author (**Richard David Shipman III**).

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
