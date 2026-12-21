# Sage-Glyco Tutorial & Walkthrough

This tutorial demonstrates how to run intact N-linked and O-linked glycopeptide identification using **Sage-Glyco** across HCD/sceHCD, EThcD/ETD, ion-trap CID, and Bruker `timsTOF-PASEF` datasets.

---

## 1. Prerequisites

Compile and test the release binaries:
```bash
cargo test --release -j 4
cargo build --release -j 4
```
Compiled binaries are placed at `target/release/sage` and `target/release/sage-glyco`.

---

## 2. Running an Intact N-Linked Glycoproteomics Search (HCD / sceHCD)

Create a `config.json` with `"glycan"` options:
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
    "fdr_threshold": 0.01
  }
}
```

Run the search:
```bash
sage-glyco config.json sample.mzML --glycan --fragmentation sce_hcd -o results/
```

### What Happens Behind the Scenes:
1. **In-Silico Digest & Sequon Indexing:** The FASTA database is digested and filtered for consensus `N-[!P]-[S|T|C]` sequons (including cross-cleavage C-terminal `N-[KR]-[STC]` sequons) with symmetric target/decoy indexing.
2. **18-Plex Oxonium Triage:** Each MS2 spectrum is scanned for 18 diagnostic carbohydrate oxonium ions (`m/z` 127.0500–657.2349), including `NeuAc` (`292.103`/`274.092`) vs. `NeuGc` (`308.098`/`290.087`) consistency.
3. **Precursor Deconvolution & $Y$-Ion Screening:** Target peptide masses are computed via $\vec{M}_{\text{target}} = M_{\text{neutral}} - \vec{M}_{\text{glycan}}$ across monoisotopic and isotopologue offsets and queried via $O(\log N)$ binary search.
4. **Regime-Aware Fragment Scoring:** Core $Y$-ions ($Y_0, Y_1, Y_{1+\text{Fuc}}, Y_2, Y_{\text{core}}$), windowed $b/y$ peptide backbone ions, complementary $b_i + y_{n-i}$ cleavage pairs, and (for `EThcD`/`ETD`) glycan-retaining $c/z^\bullet$ ions are scored.
5. **2-Pass LDA & Joint 2D FDR:** A 2-pass 7-feature Fisher LDA rescores PSMs alongside per-scan randomized decoy $Y$-ion shifting to enforce `q_value <= 0.01` and `glycan_q_value <= 0.01`.
6. **Output:** `results/results.sage_glyco.tsv` (41 columns including `glytoucan_accession` and `definition_level`), `glycan_composition_summary.csv`, and `run_metadata.json`.

---

## 3. Regime-Specific Configurations

### Hybrid EThcD (`ethcd`) & Pure ETD (`etd`)
- Set `"fragmentation_mode": "ethcd"` (or `"etd"` with `"oxonium_triage": false`).
- `c`/`z•` ions and glycan-retaining `c/z + glycan` fragments drive both peptide identification and glycosite localization (`localization_prob`, `Level1`–`Level3`).

### Ion-Trap CID (`cid`)
- Set `"fragment_tol": { "da": [-0.5, 0.5] }` and `"fragmentation_mode": "cid"` (and `"oxonium_triage": false` if low-$m/z$ cutoff excludes `m/z 204`).

### Bruker `timsTOF-PASEF` (`timstof_pasef`)
```bash
sage-glyco config.json sample_timstof.d --glycan --fragmentation timstof_pasef --tolerance-1-k0 0.05 -o results_timstof/
```
Reports `inverse_k0` ($1/K_0$) and Mason-Schamp $\text{N}_2$ collision cross section (`ccs_angstrom2`).

---

## 4. Static Glycan Database, O-Linked Search & Custom Databases

Set `"mode": "o_linked"` (or `"both"`) to search Ser/Thr-linked mucin-type glycopeptides using the built-in static N+O glycan database (`crates/sage/data/default_glycan_database.tsv`, `635` GlyTouCan-annotated entries covering N-linked, O-linked, and `NeuGc` entrapment decoys). This static database behaves analogously to a proteome FASTA file:

- **Built-in presets:** `"default"` (`635` N+O entries, used automatically when `"library"` is omitted), `"human_serum"` (`344` entries), `"plant"`, `"fungal"`, and `"viral"`.
- **Custom static TSV database:** Pass `--glycan-db /path/to/custom_glycans.tsv` on the command line or set `"database"` in `config.json` (which overrides `"library"`):

```json
"glycan": {
  "mode": "both",
  "database": "/path/to/custom_glycans.tsv"
}
```

Custom TSV files support both **minimal 1/2-column** (`composition` plus optional `decoy`/`entrapment` flag) and **8-column MIRAGE/GlyTouCan provenance** (`composition`, `glytoucan`, `definition_level`, `linkage_class`, `role`, `tier`, `species`, `source`) headers, with `#`/`%` comment lines ignored.

**Example 1 — Minimal 1/2-Column Format (Byonic / FragPipe compatible):**
```tsv
# Custom N/O glycan list (comments starting with '#' or '%' are ignored)
Hex(8)HexNAc(2)
Hex(5)HexNAc(4)NeuAc(2)
Hex(1)HexNAc(1)NeuAc(1)
Hex(5)HexNAc(4)NeuAc(1)NeuGc(1)	entrapment
```

**Example 2 — Full 8-Column MIRAGE / GlyTouCan Provenance Format:**
```tsv
composition	glytoucan	definition_level	linkage_class	role	tier	species	source
Hex(8)HexNAc(2)	G62765YT	composition	N	target	default	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(4)NeuAc(2)	G09427KT	composition	N	target	human_serum	Homo sapiens	GNOme_GlyTouCan
Hex(1)HexNAc(1)NeuAc(1)	G43417JG	composition	O	target	human_serum	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(4)NeuAc(1)NeuGc(1)	G15517QG	composition	N	entrapment	human_serum	Non-human	GNOme_GlyTouCan
```

---

## 5. Multi-File Sequential Execution

For memory-constrained workstations (e.g., 16–24 GB RAM), run files sequentially with bounded threads:
```bash
RAYON_NUM_THREADS=2 sage-glyco config.json sample.mzML --batch-size 1 --disable-telemetry-i-dont-want-to-improve-sage -o results/
```
