# Oncogenic *NRAS* Translational Pharmacology

[![Verified Reproducible](https://github.com/jmbailey-bio/NRAS/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/NRAS/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey ([ORCID: 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Target:** *NRAS* (`ENSG00000213281`, UniProt `P01111`)  
**Preprint:** [`NRAS_Translational_Pharmacology_Preprint.pdf`](NRAS_Translational_Pharmacology_Preprint.pdf) | [`NRAS_Translational_Pharmacology_Preprint.md`](NRAS_Translational_Pharmacology_Preprint.md)

## Overview

A five-pillar, 100% primary-data translational pharmacology study of oncogenic *NRAS* (Q61K/R/L/H and G12/G13) spanning melanoma, AML/myeloid, multiple myeloma, neuroblastoma, thyroid carcinoma, and rhabdomyosarcoma:

1. **Pillar 1 — Functional Genomics (`depmap_nras_analysis.py`):** Donor-deduplicated Broad DepMap 24Q4 (*n* = 1,129 donors) + Open Targets 26.12 (1,361 models) + PRISM 24Q2 drug viability + physical GRCh38 `ENST00000369535` sgRNA exon/codon mapping. Quantifies 98.2% *NRAS* essentiality, strict *NRAS* vs *KRAS*/*HRAS* mutual exclusivity, *SHOC2*–*RAF1*–*GOLGA7*/*RCE1* co-dependency, and *PTPN11*/SHP2 resistance.
2. **Pillar 2 — Multi-Cohort Raw-Read GEO RNA-Seq & CellGemma Calibration (`geo_nras_rnaseq_audit.py`):** Full-library CPM reanalysis of 6 human *NRAS*-mutant bulk RNA-seq cohorts (GSE301844, GSE190178, GSE99867, GSE245262, GSE158607, GSE111005) paired with an honest zero-shot calibration audit of 5 verbatim local CellGemma runs (`cellgemma_nras_predictions.json`).
3. **Pillar 3 — 27-Quarter FDA FAERS & Live 2025–2026 DailyMed Labels (`faers_nras_analysis.py`):** Canonical deduplicated 2020Q1–2026Q3 FAERS audit (*N* = 9,779,939 surviving cases after 60,429 deletions; 24,839 zero-leakage melanoma cases) separating pure MEK monotherapy from BRAF plus MEK dual regimens and pan-RAF tovorafenib, plus calendar-validated 4-state `THER` overlap DDI audits and live NIH DailyMed SPL XML parsing.
4. **Pillar 4 — Atomic 3D Atlas & Dynamic Lattice SASA (`pdb_nras_structure_sasa.py`):** 160-point Fibonacci Shrake–Rupley SASA across isolated, Biological Assembly 1, and dynamic `gemmi` 14 Å crystal-lattice states for 16 human structures (1.05–3.34 Å), quantifying the KRAS His95 vs NRAS Leu95 selectivity barrier and direct +6.0 Å exit-cone clearance.
5. **Pillar 5 — Offline RDKit PROTAC Blueprints (`validate_nras_protacs_rdkit.py`):** 12 RCSB CCD reference ligands and 6 strictly untested computational PROTAC blueprints (`NRAS-DEG-1..6`) targeting NRAS Switch-II (`9Y1X`), MEK1/2 (`7M0U`), and pan-RAF (`6N0P`) with C4-(*S*)-lenalidomide and authentic unmethylated (*S*,2*S*,4*R*)-VH032, verified by 19 automated RDKit and `gemmi` unit tests.

## Reproducing the Pipeline

```bash
python3 depmap_nras_analysis.py
python3 geo_nras_rnaseq_audit.py
python3 faers_nras_analysis.py
python3 pdb_nras_structure_sasa.py
python3 validate_nras_protacs_rdkit.py
python3 make_nras_figures.py
python3 build_pdf.py
```

Companion preprints: [*KRAS* Translational Study (DOI: 10.5281/zenodo.24914126)](https://doi.org/10.5281/zenodo.24914126) | [*BRAF* Translational Study (DOI: 10.5281/zenodo.24926913)](https://doi.org/10.5281/zenodo.24926913).
