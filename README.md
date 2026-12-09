# Oncogenic *NRAS* Translational Pharmacology

Not yet passed internal AI review.

[![Source and artifact checks](https://github.com/jmbailey-bio/NRAS/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/NRAS/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24948630.svg)](https://doi.org/10.5281/zenodo.24948630)

**Author:** Jacob M. Bailey ([ORCID: 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Target:** *NRAS* (`ENSG00000213281`, UniProt `P01111`)  
**Preprint DOI:** [10.5281/zenodo.24948630](https://doi.org/10.5281/zenodo.24948630)  
**Preprint:** [`NRAS_Translational_Pharmacology_Preprint.pdf`](NRAS_Translational_Pharmacology_Preprint.pdf) | [`NRAS_Translational_Pharmacology_Preprint.md`](NRAS_Translational_Pharmacology_Preprint.md)

## Overview

A five-pillar, primary-data translational pharmacology study of oncogenic *NRAS* (Q61K/R/L/H and G12/G13) spanning melanoma, AML/myeloid, multiple myeloma, neuroblastoma, thyroid carcinoma, and rhabdomyosarcoma:

1. **Pillar 1 — Functional Genomics (`depmap_nras_analysis.py`):** Donor-deduplicated Broad DepMap 24Q4 (*n* = 1,129 donors) + Open Targets 26.12 (1,361 models) + screen-stratified PRISM 24Q2 drug viability + dynamic GRCh38 `ENST00000369535` sgRNA footprint mapping. Quantifies 98.2% *NRAS* essentiality, preferential *NRAS* vs *KRAS*/*HRAS* selectivity, *SHOC2*–*RAF1* and hematologic-selective *GOLGA7* co-dependency, and *GRB2*/*PTPN11* (SHP2) resistance.
2. **Pillar 2 — Multi-Cohort Deposited-Count GEO RNA-Seq & CellGemma Calibration (`geo_nras_rnaseq_audit.py`):** Full-library CPM reanalysis of 6 human *NRAS*-mutant bulk RNA-seq cohorts (GSE301844, GSE190178, GSE99867, GSE245262, GSE158607, GSE111005; 13 contrasts) paired with an honest zero-shot calibration audit of 5 verbatim local CellGemma runs (`cellgemma_nras_predictions.json`).
3. **Pillar 3 — 27-Quarter FDA FAERS & Live 2025–2026 DailyMed Kinase Labels (`faers_nras_analysis.py`):** Canonical deduplicated 2020Q1–2026Q3 FAERS audit (*N* = 9,779,939 surviving cases after 60,429 deletions; 24,499 sequence-pure melanoma PS+SS / 22,611 PS-only cases via strict all-term allowlist purity excluding anti-MDA5 and impure co-terms) separating MEK reports without a listed BRAF partner (*n* = 578) from BRAF plus MEK dual regimens, global PS+SS pan-RAF tovorafenib (*n* = 315, disaggregated CPK lab vs rhabdomyolysis), and May 2025-approved global PS+SS avutometinib (*n* = 1,134), plus calendar-validated 4-state `THER` overlap DDI audits and 7 live NIH DailyMed kinase SPL XML labels.
4. **Pillar 4 — Atomic 3D Atlas & Dynamic Lattice SASA (`pdb_nras_structure_sasa.py`):** 160-point Fibonacci Shrake–Rupley SASA across isolated, Biological Assembly 1, and dynamic `gemmi` 14 Å crystal-lattice states for 16 human structures (1.05–3.34 Å), quantifying exact KRAS His95:NE2 (3.22 Å) vs NRAS Leu95 geometry and direct +6.0 Å exit-cone clearance (1.50 Å envelope + 1.70 Å sensitivity).
5. **Pillar 5 — Offline RDKit PROTAC Blueprints (`validate_nras_protacs_rdkit.py`):** 12 RCSB CCD reference ligands and 6 strictly untested computational PROTAC blueprints (`NRAS-DEG-1..6`) spanning GDP-state *NRAS* G12D Switch-II (`9Y1X:C10`, 4.81 Å to K88), MEK1/2 (`7M0U:C01`), and pan-RAF (`6N0P:O35`, WT BRAF Arg509 monomer) with C4-(*S*)-lenalidomide and authentic unmethylated (*S*,2*S*,4*R*)-VH032, verified by 19 automated RDKit and `gemmi` unit tests.

## Reproducing the Pipeline

External clean checkouts require provisioning versioned primary data under `.cache/` before executing the scripts: Broad DepMap 24Q4 (`CRISPRGeneEffect.csv`, `Model.csv`, `OmicsSomaticMutations.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `CRISPRInferredCommonEssentials.csv`) and PRISM 24Q2 (`PRISMOncologyReference_24Q2_*.csv`) from Figshare/DepMap Portal, the Open Targets 26.12 `ENSG00000213281` GraphQL snapshot (`.cache/opentargets_nras_full.json`), the 6 GEO series supplementary count matrices, the 27 FDA FAERS ASCII QDE ZIP archives (`faers_ascii_2020q1.zip`–`2026q3.zip`), the 7 NIH DailyMed SPL XMLs, and the 16 RCSB PDB mmCIF files (scripts automatically fetch GEO, DailyMed, and RCSB assets when absent).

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
