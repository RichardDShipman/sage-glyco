# Sage-Glyco Tutorial & Walkthrough

This tutorial demonstrates how to run intact N-linked and O-linked glycopeptide identification using **Sage-Glyco**.

---

## 1. Prerequisites
Compile the release binaries:
```bash
cargo build --release
```
Binaries will be placed in `target/release/sage` and `target/release/sage-glyco`.

---

## 2. Running an Intact N-Linked Glycoproteomics Search
Use the provided example configuration:
```bash
sage-glyco examples/sage_glyco_n_linked.json /path/to/calibrated_sample.mzML -o results/
```

### What Happens Behind the Scenes:
1. **In-Silico Digest:** The UniProt FASTA database is digested in-silico with trypsin, and candidate peptides are filtered for consensus $N\text{-}[!P]\text{-}[S|T]$ sequons with Carbamidomethyl Cysteine.
2. **Diagnostic Oxonium Triage:** Each MS2 spectrum is scanned for diagnostic carbohydrate oxonium ions ($m/z$ 204.0866, 366.1395, etc.). Non-glycopeptide spectra are rejected in microseconds.
3. **SIMD Vectorized Search:** Target peptide masses are computed via $\vec{M}_{\text{target}} = M_{\text{neutral}} - \vec{M}_{\text{glycan}}$ and queried against the sorted indexed peptide mass array via binary search in $<0.2$ ms.
4. **Fragment Scoring:** Core peptide ions ($Y_0$, $Y_1$) and backbone $b/y$ series are scored.
5. **Output:** A tab-separated value (TSV) identification table is emitted to `results/`.

---

## 3. Running an Intact Mucin-Type O-Linked Glycoproteomics Search
```bash
sage-glyco examples/sage_glyco_o_linked.json /path/to/calibrated_sample.mzML -o results/
```
In O-linked mode, candidate peptides containing Ser/Thr residues are matched against the canonical mucin O-glycan library (Core 1, Core 2, Core 3, Core 4, Tn, and Sialyl-Tn).

---

## 4. Multi-File Parallel Search
Sage-Glyco automatically scales across multiple CPU threads:
```bash
sage-glyco examples/sage_glyco_n_linked.json cohort/*.mzML --batch-size 4 -o cohort_results/
```
Output files conform strictly to the **MIRAGE-2026** reporting standard.
