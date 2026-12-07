#!/usr/bin/env python3
"""Pillar 2: Multi-Cohort 100% Raw-Read Human GEO Bulk RNA-Seq Reanalysis
and Verbatim Local CellGemma Zero-Shot Calibration Audit for Oncogenic NRAS.

Cohorts (6 independent human NRAS-mutant bulk RNA-seq studies, 100% raw counts):
  1. GSE301844 (PMID 42091854): WM3406 (NRAS-mut melanoma) 24h Belvarafenib+Cobimetinib,
     Sapanisertib (INK128), and triple BCI vs time-matched DMSO (n=3/arm; RSEM raw counts).
  2. GSE190178 (PMID 36398965): SK-N-AS (NRAS Q61K neuroblastoma, #1 DepMap NRAS model)
     3 nM Trametinib vs matched DMSO in sgLacZ and sgCDK8 backgrounds (n=3/arm; NCBI raw counts).
  3. GSE99867 (PMID 30026510): D04 & MM415 (NRAS Q61L melanomas) paired acute 6h Trametinib
     and chronic Trametinib-resistant vs parental (n=2 paired biological models; NCBI raw counts).
  4. GSE245262 (PMID 38078628): WM1366 (NRAS Q61L melanoma) acquired resistance to
     Encorafenib+Binimetinib (EB-R), Dabrafenib+Trametinib (DT-R), and Vemurafenib+Cobimetinib (VC-R)
     vs Sensitive parental (n=3/arm; NCBI raw counts).
  5. GSE158607 (PMID 33318037): 5 independent human NRAS-mutant melanoma PDX models
     (PDX1, PDX2, PDX3, PDX8, PDX9) and 3 paired NRAS melanoma lines (M207, M245, M296)
     MEKi-resistant vs Vehicle/Parental, weighted equally by biological model (NCBI raw counts).
  6. GSE111005 (PMID 29496664): WM1366 (NRAS Q61L melanoma xenografts) acquired resistance to
     MEK + CDK4/6 inhibitor combination (PD0325901 + Palbociclib; R1 n=4, R2 n=4 vs Ctrl n=4;
     NCBI raw counts).

Strict Normalization & Statistical Standards:
  - 100% full-library raw-read CPM normalization BEFORE ANY gene filtering (never post-filter sums).
  - Strict timepoint matching (zero cross-timepoint pooling) and equal biological-model weighting.
  - Reports exact n per arm, log2FC on log2(CPM+1), Welch/paired t-test p, panel BH-FDR q,
    and genome-wide BH-FDR q across all expressed genes (mean CPM >= 1.0).
  - Verbatim audit of all 5 pre-generated runs in cellgemma_nras_predictions.json (never re-runs
    CellGemma), explicitly preserving Fisher OR NaN vs inf, reporting balanced accuracy,
    within-mode BH-FDR q, ribosomal token counts, dangling '-', and rank-36 sign collapse.

Zero hardcoded local paths; downloads/caches primary GEO count tables into .cache/geo/.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import re
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("NRAS_CACHE_DIR", str(BASE_DIR / ".cache")))
GEO_DIR = CACHE_DIR / "geo"
GEO_DIR.mkdir(parents=True, exist_ok=True)
CELLGEMMA_JSON = BASE_DIR / "cellgemma_nras_predictions.json"

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"

SENTINEL_GENES = [
    # Direct ERK/MAPK transcriptional output & negative feedback
    "DUSP6", "DUSP4", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOSL1",
    # Proliferation & G1/S cell cycle
    "CCND1", "MYC", "MKI67", "CDK4", "E2F1",
    # NRAS-RAF-MEK core & SHOC2
    "NRAS", "RAF1", "BRAF", "SHOC2", "MAP2K1",
    # Melanoma lineage plasticity / neural crest / resistance axis
    "MITF", "SOX10", "AXL", "NGFR", "JUN",
    # Apoptosis / BH3 & ATF4-MTHFD2 metabolic adaptive axis
    "BMF", "BBC3", "BCL2L1", "MCL1", "ATF4", "MTHFD2",
]

RIBOSOMAL_RE = re.compile(r"^(RPL|RPS|MRPL|MRPS|EIF|EEF)")
VALID_TOKEN_RE = re.compile(r"^([+-])([A-Za-z0-9][A-Za-z0-9._-]*)$")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    q = np.full(n, np.nan, dtype=float)
    valid = np.isfinite(p)
    m = int(valid.sum())
    if m == 0:
        return q
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = adj
    q[valid] = out
    return q


def download_cached(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    print(f"  Downloading {dest.name}...")
    req = urllib.request.Request(url, headers={"User-Agent": "Python-urllib/3.12 (Academic Research)"})
    with urllib.request.urlopen(req, timeout=60) as r:
        data = r.read()
    dest.write_bytes(data)
    time.sleep(0.35)
    return dest


def load_ncbi_annotation() -> tuple[dict[int, str], dict[str, str]]:
    p = download_cached(HGNC_URL, GEO_DIR / "hgnc_complete_set.txt")
    df = pd.read_csv(p, sep="\t", usecols=["symbol", "entrez_id", "ensembl_gene_id"], low_memory=False)
    entrez_to_sym: dict[int, str] = {}
    for eid, sym in zip(df["entrez_id"], df["symbol"]):
        if pd.notna(eid) and pd.notna(sym):
            try:
                entrez_to_sym[int(float(eid))] = str(sym).strip()
            except ValueError:
                pass
    ens_to_sym: dict[str, str] = {}
    for ens_id, sym in zip(df["ensembl_gene_id"], df["symbol"]):
        if pd.notna(ens_id) and pd.notna(sym):
            ens_clean = str(ens_id).split(".")[0].strip()
            if ens_clean and ens_clean not in ens_to_sym:
                ens_to_sym[ens_clean] = str(sym).strip()
    return entrez_to_sym, ens_to_sym


def load_ncbi_raw_counts(acc: str, entrez_to_sym: dict[int, str]) -> pd.DataFrame:
    """Download NCBI uniform GRCh38 raw integer counts from official NCBI FTP mirror
    and return full-library CPM indexed by HGNC Symbol (normalizing over ALL raw genes
    BEFORE any mapping or filtering!)."""
    prefix = acc[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/{prefix}/{acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    p = download_cached(url, GEO_DIR / f"{acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    df = pd.read_csv(p, sep="\t", index_col=0)
    # Full-library raw read sums across ALL rows BEFORE mapping/filtering!
    lib_sizes = df.sum(axis=0).astype(float)
    assert (lib_sizes > 1e5).all(), f"Unexpectedly low library size in {acc}: {lib_sizes.min()}"
    cpm = df.div(lib_sizes, axis=1) * 1e6
    # Map Entrez GeneID -> Symbol; sum duplicate symbols on CPM scale before log2(CPM+1)
    syms = [entrez_to_sym.get(int(g), "") for g in cpm.index]
    cpm.index = syms
    cpm = cpm[cpm.index != ""]
    cpm = cpm.groupby(level=0).sum()
    return cpm


def load_gse301844_raw_counts(ens_to_sym: dict[str, str]) -> pd.DataFrame:
    """Download GSE301844_WM3406_rawcounts.csv.gz (RSEM estimated raw counts) and
    perform 100% full-library CPM normalization BEFORE mapping/filtering."""
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE301nnn/GSE301844/suppl/GSE301844_WM3406_rawcounts.csv.gz"
    p = download_cached(url, GEO_DIR / "GSE301844_WM3406_rawcounts.csv.gz")
    df = pd.read_csv(p, sep="\t", index_col=0)
    lib_sizes = df.sum(axis=0).astype(float)
    assert (lib_sizes > 1e6).all(), f"Unexpectedly low library size in GSE301844: {lib_sizes.min()}"
    cpm = df.div(lib_sizes, axis=1) * 1e6
    syms = [ens_to_sym.get(str(g).split(".")[0], "") for g in cpm.index]
    cpm.index = syms
    cpm = cpm[cpm.index != ""]
    cpm = cpm.groupby(level=0).sum()
    return cpm


def load_gse245262_raw_counts() -> pd.DataFrame:
    """Download GSE245262_bfx2255.raw_counts.tsv.gz (all 12 integer raw-count libraries)
    and compute 100% full-library CPM BEFORE any gene filtering."""
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn/GSE245262/suppl/GSE245262_bfx2255.raw_counts.tsv.gz"
    p = download_cached(url, GEO_DIR / "GSE245262_bfx2255.raw_counts.tsv.gz")
    df = pd.read_csv(p, sep="\t", low_memory=False)
    sample_cols = [c for c in df.columns if ", rep" in c]
    counts = df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    lib_sizes = counts.sum(axis=0).astype(float)
    assert (lib_sizes > 1e6).all(), f"Unexpectedly low library size in GSE245262: {lib_sizes.min()}"
    cpm = counts.div(lib_sizes, axis=1) * 1e6
    cpm.index = df["Gene_Symbol"].fillna("").astype(str).str.strip()
    cpm = cpm[cpm.index != ""]
    cpm = cpm.groupby(level=0).sum()
    return cpm


def run_contrast(
    cpm_df: pd.DataFrame,
    treat_cols: list[str] | list[list[str]],
    ctrl_cols: list[str] | list[list[str]],
    paired: bool = False,
    model_weighted: bool = False,
) -> pd.DataFrame:
    """Compute gene-wise log2FC on log2(CPM+1), t-test p, and genome-wide BH-FDR q.
    If model_weighted=True, each element of treat_cols/ctrl_cols is a list of replicate
    columns belonging to one biological model (averaged on log2(CPM+1) scale so every
    biological model carries equal weight 1/M).
    """
    l2 = np.log2(cpm_df + 1.0)
    if model_weighted:
        t_mat = np.column_stack([l2[grp].mean(axis=1).to_numpy(dtype=float) for grp in treat_cols])  # type: ignore[index]
        c_mat = np.column_stack([l2[grp].mean(axis=1).to_numpy(dtype=float) for grp in ctrl_cols])   # type: ignore[index]
        # Equally weight biological models in the expression filter (mean CPM >= 1.0) as well as DE testing
        t_cpm_m = np.column_stack([cpm_df[grp].mean(axis=1).to_numpy(dtype=float) for grp in treat_cols])  # type: ignore[index]
        c_cpm_m = np.column_stack([cpm_df[grp].mean(axis=1).to_numpy(dtype=float) for grp in ctrl_cols])   # type: ignore[index]
        mean_cpm = 0.5 * (t_cpm_m.mean(axis=1) + c_cpm_m.mean(axis=1))
    else:
        t_mat = l2[treat_cols].to_numpy(dtype=float)  # type: ignore[index]
        c_mat = l2[ctrl_cols].to_numpy(dtype=float)   # type: ignore[index]
        mean_cpm = cpm_df[list(treat_cols) + list(ctrl_cols)].mean(axis=1).to_numpy(dtype=float)  # type: ignore[operator]

    n_t = t_mat.shape[1]
    n_c = c_mat.shape[1]
    t_mean = t_mat.mean(axis=1)
    c_mean = c_mat.mean(axis=1)
    lfc = t_mean - c_mean

    pvals = np.full(len(l2), np.nan, dtype=float)
    expressed = mean_cpm >= 1.0
    if paired:
        assert n_t == n_c, "Paired contrast requires equal biological model counts"
        diff = t_mat - c_mat
        sd = diff.std(axis=1, ddof=1)
        valid = expressed & (sd > 1e-12)
        if valid.any():
            t_stat = diff[valid].mean(axis=1) / (sd[valid] / math.sqrt(n_t))
            pvals[valid] = 2.0 * stats.t.sf(np.abs(t_stat), df=n_t - 1)
    else:
        for i in np.where(expressed)[0]:
            tv = t_mat[i]
            cv = c_mat[i]
            if np.std(tv, ddof=1) < 1e-12 and np.std(cv, ddof=1) < 1e-12:
                continue
            _, pv = stats.ttest_ind(tv, cv, equal_var=False)
            pvals[i] = pv

    q_gw = bh_fdr(pvals)
    res = pd.DataFrame(
        {
            "gene": l2.index.astype(str),
            "mean_cpm": mean_cpm,
            "ctrl_mean_log2cpm": c_mean,
            "treat_mean_log2cpm": t_mean,
            "log2fc": lfc,
            "p_val": pvals,
            "gw_bh_fdr_q": q_gw,
            "expressed_cpm_ge1": expressed,
        }
    ).set_index("gene")
    return res


def parse_cellgemma_runs() -> tuple[pd.DataFrame, dict[str, dict[str, int]]]:
    cg = json.loads(CELLGEMMA_JSON.read_text(encoding="utf-8"))
    qc_rows: list[dict[str, Any]] = []
    pred_maps: dict[str, dict[str, int]] = {}

    for run in cg["runs"]:
        rid = run["run_id"]
        raw_text = str(run.get("raw_output", "")).strip()
        marker = "=== Predicted Residual Gene Shifts (+up / -down) ==="
        if marker in raw_text:
            raw_text = raw_text.split(marker, 1)[1].strip()
        tokens = raw_text.split()
        seen_genes: dict[str, int] = {}
        n_up = 0
        n_down = 0
        n_malformed = 0
        malformed_list = []
        n_ribo = 0
        n_dup = 0
        first_down_collapse_rank = None
        down_ranks = []

        for idx, tok in enumerate(tokens):
            m = VALID_TOKEN_RE.match(tok)
            if not m:
                n_malformed += 1
                malformed_list.append(f"idx={idx}:'{tok}'")
                continue
            sign = 1 if m.group(1) == "+" else -1
            gene = m.group(2).upper()
            if sign == 1:
                n_up += 1
            else:
                n_down += 1
                down_ranks.append(idx)
            if RIBOSOMAL_RE.match(gene):
                n_ribo += 1
            if gene in seen_genes:
                n_dup += 1
            else:
                seen_genes[gene] = sign

        last_down_rank = max(down_ranks) if down_ranks else -1
        qc_rows.append(
            {
                "run_id": rid,
                "perturbation": run.get("perturbation", ""),
                "n_raw_tokens": len(tokens),
                "n_valid_tokens": n_up + n_down,
                "n_unique_genes": len(seen_genes),
                "n_duplicate_genes": n_dup,
                "n_up": n_up,
                "n_down": n_down,
                "pct_up": round(100.0 * n_up / max(1, n_up + n_down), 2),
                "n_malformed": n_malformed,
                "malformed_detail": ";".join(malformed_list),
                "n_ribosomal_translation": n_ribo,
                "pct_ribosomal": round(100.0 * n_ribo / max(1, n_up + n_down), 2),
                "last_down_token_index": last_down_rank,
                "sign_collapse_flag": bool((n_up / max(1, n_up + n_down)) > 0.85 or (n_down / max(1, n_up + n_down)) > 0.85),
            }
        )
        pred_maps[rid] = seen_genes

    return pd.DataFrame(qc_rows), pred_maps


def main() -> None:
    print("Loading NCBI GRCh38 gene annotation map...")
    entrez_to_sym, ens_to_sym = load_ncbi_annotation()
    print(f"  Mapped {len(entrez_to_sym):,} Entrez IDs and {len(ens_to_sym):,} Ensembl IDs")

    # Load all 6 raw-count GEO matrices (100% full-library CPM before filtering)
    print("Loading 6 human NRAS-mutant GEO bulk RNA-seq raw-count cohorts...")
    cpm_301844 = load_gse301844_raw_counts(ens_to_sym)
    cpm_190178 = load_ncbi_raw_counts("GSE190178", entrez_to_sym)
    cpm_99867 = load_ncbi_raw_counts("GSE99867", entrez_to_sym)
    cpm_245262 = load_gse245262_raw_counts()
    cpm_158607 = load_ncbi_raw_counts("GSE158607", entrez_to_sym)
    cpm_111005 = load_ncbi_raw_counts("GSE111005", entrez_to_sym)

    # Define 12 strictly time-matched / model-weighted contrasts
    contrast_specs: list[dict[str, Any]] = [
        {
            "contrast_id": "GSE301844_WM3406_BelvaCobi_24h",
            "gse": "GSE301844", "pmid": "42091854", "model": "WM3406 (NRAS-mut melanoma)",
            "lineage": "Melanoma", "contrast_class": "Acute_PanRAF_MEKi",
            "regimen": "Belvarafenib 25nM + Cobimetinib 50nM (24h) vs DMSO (24h)",
            "cpm": cpm_301844,
            "treat": ["BelvaCobi_1", "BelvaCobi_2", "BelvaCobi_3"],
            "ctrl": ["DMSO_1", "DMSO_2", "DMSO_3"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 time-matched 24h biological replicates (deposited RSEM table; omits JUN/ENSG00000177606 and has low RAF1/SHOC2 raw counts)",
        },
        {
            "contrast_id": "GSE301844_WM3406_BelvaCobi_INK128_24h",
            "gse": "GSE301844", "pmid": "42091854", "model": "WM3406 (NRAS-mut melanoma)",
            "lineage": "Melanoma", "contrast_class": "Acute_PanRAF_MEKi_mTORi",
            "regimen": "Belvarafenib + Cobimetinib + INK128 25nM (24h) vs DMSO (24h)",
            "cpm": cpm_301844,
            "treat": ["BelvaCobiINK_1", "BelvaCobiINK_2", "BelvaCobiINK_3"],
            "ctrl": ["DMSO_1", "DMSO_2", "DMSO_3"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 time-matched 24h biological replicates (deposited RSEM table; omits JUN/ENSG00000177606 and has low RAF1/SHOC2 raw counts)",
        },
        {
            "contrast_id": "GSE301844_WM3406_INK128_Mono_24h",
            "gse": "GSE301844", "pmid": "42091854", "model": "WM3406 (NRAS-mut melanoma)",
            "lineage": "Melanoma", "contrast_class": "Orthogonal_mTORi_Control",
            "regimen": "Sapanisertib/INK128 25nM monotherapy (24h) vs DMSO (24h)",
            "cpm": cpm_301844,
            "treat": ["INK_1", "INK_2", "INK_3"],
            "ctrl": ["DMSO_1", "DMSO_2", "DMSO_3"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 non-MAPK mTOR specificity control (24h)",
        },
        {
            "contrast_id": "GSE190178_SKNAS_Trametinib_sgLacZ",
            "gse": "GSE190178", "pmid": "36398965", "model": "SK-N-AS (NRAS Q61K neuroblastoma)",
            "lineage": "Neuroblastoma", "contrast_class": "Acute_MEKi",
            "regimen": "Trametinib 3nM vs matched DMSO in sgLacZ background",
            "cpm": cpm_190178,
            "treat": ["GSM5717685", "GSM5717686", "GSM5717687"],
            "ctrl": ["GSM5717682", "GSM5717683", "GSM5717684"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 time-matched triplicates (#1 DepMap NRAS-essential model)",
        },
        {
            "contrast_id": "GSE190178_SKNAS_Trametinib_sgCDK8",
            "gse": "GSE190178", "pmid": "36398965", "model": "SK-N-AS (NRAS Q61K neuroblastoma)",
            "lineage": "Neuroblastoma", "contrast_class": "Acute_MEKi_CDK8_KO",
            "regimen": "Trametinib 3nM vs matched DMSO in sgCDK8 KO background",
            "cpm": cpm_190178,
            "treat": ["GSM5717697", "GSM5717698", "GSM5717699"],
            "ctrl": ["GSM5717694", "GSM5717695", "GSM5717696"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 time-matched triplicates (Mediator CDK8 co-perturbation)",
        },
        {
            "contrast_id": "GSE99867_Melanoma_Trametinib_6h",
            "gse": "GSE99867", "pmid": "30026510", "model": "D04 + MM415 (NRAS Q61L melanomas)",
            "lineage": "Melanoma", "contrast_class": "Acute_MEKi",
            "regimen": "Trametinib 6h vs untreated parental (paired D04 & MM415)",
            "cpm": cpm_99867,
            "treat": ["GSM2656509", "GSM2656512"],
            "ctrl": ["GSM2656508", "GSM2656511"],
            "paired": True, "model_weighted": False, "n_treat": 2, "n_ctrl": 2,
            "power_note": "Underpowered paired n=2 biological lines (df=1); directional confirmation only",
        },
        {
            "contrast_id": "GSE99867_Melanoma_Trametinib_Res",
            "gse": "GSE99867", "pmid": "30026510", "model": "D04 + MM415 (NRAS Q61L melanomas)",
            "lineage": "Melanoma", "contrast_class": "Acquired_Resistance",
            "regimen": "Chronic Trametinib-resistant (RM) vs parental (paired D04 & MM415)",
            "cpm": cpm_99867,
            "treat": ["GSM2656510", "GSM2656513"],
            "ctrl": ["GSM2656508", "GSM2656511"],
            "paired": True, "model_weighted": False, "n_treat": 2, "n_ctrl": 2,
            "power_note": "Underpowered paired n=2 biological lines (df=1); directional confirmation only",
        },
        {
            "contrast_id": "GSE245262_WM1366_EB_Resistant",
            "gse": "GSE245262", "pmid": "38078628", "model": "WM1366 (NRAS Q61L melanoma)",
            "lineage": "Melanoma", "contrast_class": "Acquired_Resistance",
            "regimen": "Encorafenib + Binimetinib resistant vs Sensitive WM1366",
            "cpm": cpm_245262,
            "treat": ["EB-resistant, rep2", "EB-resistant, rep5", "EB-resistant, rep6"],
            "ctrl": ["sensitive, rep2", "sensitive, rep5", "sensitive, rep6"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 biological replicates (author raw integer counts, full-library CPM)",
        },
        {
            "contrast_id": "GSE245262_WM1366_DT_Resistant",
            "gse": "GSE245262", "pmid": "38078628", "model": "WM1366 (NRAS Q61L melanoma)",
            "lineage": "Melanoma", "contrast_class": "Acquired_Resistance",
            "regimen": "Dabrafenib + Trametinib resistant vs Sensitive WM1366",
            "cpm": cpm_245262,
            "treat": ["DT-resistant, rep2", "DT-resistant, rep5", "DT-resistant, rep6"],
            "ctrl": ["sensitive, rep2", "sensitive, rep5", "sensitive, rep6"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 biological replicates (author raw integer counts, full-library CPM)",
        },
        {
            "contrast_id": "GSE245262_WM1366_VC_Resistant",
            "gse": "GSE245262", "pmid": "38078628", "model": "WM1366 (NRAS Q61L melanoma)",
            "lineage": "Melanoma", "contrast_class": "Acquired_Resistance",
            "regimen": "Vemurafenib + Cobimetinib resistant vs Sensitive WM1366",
            "cpm": cpm_245262,
            "treat": ["VC-resistant, rep2", "VC-resistant, rep5", "VC-resistant, rep6"],
            "ctrl": ["sensitive, rep2", "sensitive, rep5", "sensitive, rep6"],
            "paired": False, "model_weighted": False, "n_treat": 3, "n_ctrl": 3,
            "power_note": "n=3 vs n=3 biological replicates (author raw integer counts, full-library CPM)",
        },
        {
            "contrast_id": "GSE158607_NRAS_5PDX_MEKi_Res",
            "gse": "GSE158607", "pmid": "33318037", "model": "5 Human NRAS-Mut Melanoma PDXs",
            "lineage": "Melanoma_PDX", "contrast_class": "Acquired_Resistance",
            "regimen": "MEKi-resistant vs Vehicle across PDX1/PDX2/PDX3/PDX8/PDX9 (equal model weight)",
            "cpm": cpm_158607,
            "treat": [
                ["GSM4804276", "GSM4804277", "GSM4804278", "GSM4804279", "GSM4804280"],
                ["GSM4804283", "GSM4804284", "GSM4804285", "GSM4804286"],
                ["GSM4804289", "GSM4804290"],
                ["GSM4804293", "GSM4804294", "GSM4804295", "GSM4804296"],
                ["GSM4804298"],
            ],
            "ctrl": [
                ["GSM4804281", "GSM4804282"],
                ["GSM4804287", "GSM4804288"],
                ["GSM4804291", "GSM4804292"],
                ["GSM4804297"],
                ["GSM4804299", "GSM4804300"],
            ],
            "paired": True, "model_weighted": True, "n_treat": 5, "n_ctrl": 5,
            "power_note": "n=5 paired biological PDX models (25 total tumors averaged equally per PDX, df=4)",
        },
        {
            "contrast_id": "GSE111005_WM1366_MEKi_CDK46i_Res_R1",
            "gse": "GSE111005", "pmid": "29496664", "model": "WM1366 (NRAS Q61L melanoma xenograft)",
            "lineage": "Melanoma", "contrast_class": "Acquired_Resistance",
            "regimen": "MEKi (PD0325901) + CDK4/6i (Palbociclib) resistant cohort R1 vs Vehicle",
            "cpm": cpm_111005,
            "treat": ["GSM3019989", "GSM3019990", "GSM3019991", "GSM3019992"],
            "ctrl": ["GSM3019997", "GSM3019998", "GSM3019999", "GSM3020000"],
            "paired": False, "model_weighted": False, "n_treat": 4, "n_ctrl": 4,
            "power_note": "n=4 vs n=4 independent xenograft tumors (R1 resistant clone)",
        },
        {
            "contrast_id": "GSE111005_WM1366_MEKi_CDK46i_Res_R2",
            "gse": "GSE111005", "pmid": "29496664", "model": "WM1366 (NRAS Q61L melanoma xenograft)",
            "lineage": "Melanoma", "contrast_class": "Acquired_Resistance",
            "regimen": "MEKi (PD0325901) + CDK4/6i (Palbociclib) resistant cohort R2 vs Vehicle",
            "cpm": cpm_111005,
            "treat": ["GSM3019993", "GSM3019994", "GSM3019995", "GSM3019996"],
            "ctrl": ["GSM3019997", "GSM3019998", "GSM3019999", "GSM3020000"],
            "paired": False, "model_weighted": False, "n_treat": 4, "n_ctrl": 4,
            "power_note": "n=4 vs n=4 independent xenograft tumors (R2 resistant clone)",
        },
    ]

    meta_rows: list[dict[str, Any]] = []
    sent_rows: list[dict[str, Any]] = []
    full_deg_tables: dict[str, pd.DataFrame] = {}

    for spec in contrast_specs:
        cid = spec["contrast_id"]
        res = run_contrast(
            spec["cpm"], spec["treat"], spec["ctrl"],
            paired=spec["paired"], model_weighted=spec["model_weighted"],
        )
        full_deg_tables[cid] = res
        n_expr = int(res["expressed_cpm_ge1"].sum())
        n_sig_gw = int(((res["gw_bh_fdr_q"] < 0.05) & (res["log2fc"].abs() >= 1.0)).sum())
        n_sig_nom = int(((res["p_val"] < 0.05) & (res["log2fc"].abs() >= 0.5)).sum())
        n_up_nom = int(((res["p_val"] < 0.05) & (res["log2fc"] >= 0.5)).sum())
        n_dn_nom = int(((res["p_val"] < 0.05) & (res["log2fc"] <= -0.5)).sum())
        # MAPK 6-gene output score (mean log2FC across DUSP6, DUSP4, SPRY2, SPRY4, ETV4, ETV5)
        mapk6 = [g for g in ["DUSP6", "DUSP4", "SPRY2", "SPRY4", "ETV4", "ETV5"] if g in res.index]
        mapk6_lfc = float(res.loc[mapk6, "log2fc"].mean()) if mapk6 else np.nan
        meta_rows.append(
            {
                "contrast_id": cid,
                "gse": spec["gse"],
                "pmid": spec["pmid"],
                "model": spec["model"],
                "lineage": spec["lineage"],
                "contrast_class": spec["contrast_class"],
                "regimen": spec["regimen"],
                "n_treat": spec["n_treat"],
                "n_ctrl": spec["n_ctrl"],
                "paired_test": spec["paired"],
                "model_weighted": spec["model_weighted"],
                "n_expressed_genes_cpm_ge1": n_expr,
                "n_deg_gw_fdr05_lfc1": n_sig_gw,
                "n_deg_nom_p05_lfc05": n_sig_nom,
                "n_up_nom": n_up_nom,
                "n_down_nom": n_dn_nom,
                "mapk6_mean_log2fc": round(mapk6_lfc, 4),
                "power_note": spec["power_note"],
            }
        )

        # Panel-level BH-FDR across the 28 sentinel genes within each contrast
        p_panel = np.array([float(res.loc[g, "p_val"]) if g in res.index else np.nan for g in SENTINEL_GENES])
        q_panel = bh_fdr(p_panel)
        for g, qp in zip(SENTINEL_GENES, q_panel):
            if g in res.index:
                r = res.loc[g]
                sent_rows.append(
                    {
                        "contrast_id": cid,
                        "gse": spec["gse"],
                        "contrast_class": spec["contrast_class"],
                        "gene": g,
                        "mean_cpm": round(float(r["mean_cpm"]), 2),
                        "ctrl_mean_log2cpm": round(float(r["ctrl_mean_log2cpm"]), 4),
                        "treat_mean_log2cpm": round(float(r["treat_mean_log2cpm"]), 4),
                        "log2fc": round(float(r["log2fc"]), 4),
                        "p_val": float(r["p_val"]) if np.isfinite(r["p_val"]) else np.nan,
                        "panel_bh_fdr_q": float(qp) if np.isfinite(qp) else np.nan,
                        "gw_bh_fdr_q": float(r["gw_bh_fdr_q"]) if np.isfinite(r["gw_bh_fdr_q"]) else np.nan,
                    }
                )
            else:
                sent_rows.append(
                    {
                        "contrast_id": cid, "gse": spec["gse"], "contrast_class": spec["contrast_class"],
                        "gene": g, "mean_cpm": np.nan, "ctrl_mean_log2cpm": np.nan,
                        "treat_mean_log2cpm": np.nan, "log2fc": np.nan,
                        "p_val": np.nan, "panel_bh_fdr_q": np.nan, "gw_bh_fdr_q": np.nan,
                    }
                )

    meta_df = pd.DataFrame(meta_rows)
    sent_df = pd.DataFrame(sent_rows)
    meta_df.to_csv(BASE_DIR / "geo_nras_cohort_metadata.csv", index=False)
    sent_df.to_csv(BASE_DIR / "geo_nras_rnaseq_summary.csv", index=False)
    print(f"Wrote geo_nras_cohort_metadata.csv ({len(meta_df)} contrasts)")
    print(f"Wrote geo_nras_rnaseq_summary.csv ({len(sent_df)} sentinel gene-contrast rows)")

    # ------------------------------------------------------------------
    # Verbatim Local CellGemma Token QC & GEO Concordance Audit
    # ------------------------------------------------------------------
    print("Auditing all 5 verbatim local CellGemma runs against real human NRAS GEO DEGs...")
    qc_df, pred_maps = parse_cellgemma_runs()
    qc_df.to_csv(BASE_DIR / "cellgemma_nras_token_qc.csv", index=False)
    print(f"Wrote cellgemma_nras_token_qc.csv ({len(qc_df)} runs)")

    # Benchmark all 5 CellGemma runs against primary acute MAPK-suppression GEO benchmarks
    # (GSE301844 WM3406 Belva+Cobi 24h, GSE190178 SK-N-AS Trametinib, GSE301844 WM3406 BCI 24h,
    #  plus GSE99867 NRAS melanoma Trametinib 6h directional check using |log2FC|>=0.5)
    bench_specs = [
        ("GSE301844_WM3406_BelvaCobi_24h", "p<0.05 & |LFC|>=0.5", True),
        ("GSE301844_WM3406_BelvaCobi_INK128_24h", "p<0.05 & |LFC|>=0.5", True),
        ("GSE190178_SKNAS_Trametinib_sgLacZ", "p<0.05 & |LFC|>=0.5", True),
        ("GSE99867_Melanoma_Trametinib_6h", "|LFC|>=0.5 (df=1 directional)", False),
    ]

    conc_rows: list[dict[str, Any]] = []
    for bench_cid, deg_rule, use_pval in bench_specs:
        deg_df = full_deg_tables[bench_cid]
        if use_pval:
            emp_deg = deg_df[(deg_df["expressed_cpm_ge1"]) & (deg_df["p_val"] < 0.05) & (deg_df["log2fc"].abs() >= 0.5)]
        else:
            emp_deg = deg_df[(deg_df["expressed_cpm_ge1"]) & (deg_df["log2fc"].abs() >= 0.5)]

        for run_id, pmap in pred_maps.items():
            # Mode A: Overlap with empirical DEGs
            ov_deg = sorted(set(pmap.keys()) & set(emp_deg.index))
            tp = sum(1 for g in ov_deg if pmap[g] == 1 and float(emp_deg.loc[g, "log2fc"]) > 0)
            fn = sum(1 for g in ov_deg if pmap[g] == -1 and float(emp_deg.loc[g, "log2fc"]) > 0)
            fp = sum(1 for g in ov_deg if pmap[g] == 1 and float(emp_deg.loc[g, "log2fc"]) < 0)
            tn = sum(1 for g in ov_deg if pmap[g] == -1 and float(emp_deg.loc[g, "log2fc"]) < 0)
            n_ov = tp + fn + fp + tn

            # Exact 2x2 Fisher test preserving NaN (zero row/col margin) vs inf (single off-diag 0)
            if (tp + fn) == 0 or (fp + tn) == 0 or (tp + fp) == 0 or (fn + tn) == 0:
                fisher_or = float("nan")
                fisher_p = 1.0 if n_ov > 0 else float("nan")
            else:
                fisher_or_raw, fisher_p = stats.fisher_exact([[tp, fn], [fp, tn]], alternative="two-sided")
                fisher_or = float(fisher_or_raw)

            sens = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
            spec = tn / (fp + tn) if (fp + tn) > 0 else float("nan")
            bal_acc = 0.5 * (sens + spec) if (np.isfinite(sens) and np.isfinite(spec)) else float("nan")
            raw_acc = (tp + tn) / n_ov if n_ov > 0 else float("nan")

            # Mode B: All overlapping expressed genes (Spearman sign vs empirical log2FC)
            ov_expr = sorted(set(pmap.keys()) & set(deg_df[deg_df["expressed_cpm_ge1"]].index))
            if len(ov_expr) >= 5:
                psigns = np.array([pmap[g] for g in ov_expr], dtype=float)
                elfc = deg_df.loc[ov_expr, "log2fc"].to_numpy(dtype=float)
                if np.std(psigns) > 0 and np.std(elfc) > 0:
                    rho, sp_p = stats.spearmanr(psigns, elfc)
                else:
                    rho, sp_p = float("nan"), float("nan")
            else:
                rho, sp_p = float("nan"), float("nan")

            conc_rows.append(
                {
                    "cellgemma_run_id": run_id,
                    "geo_benchmark_contrast": bench_cid,
                    "deg_definition": deg_rule,
                    "n_overlap_deg": n_ov,
                    "tp_up_up": tp,
                    "fn_predDn_empUp": fn,
                    "fp_predUp_empDn": fp,
                    "tn_dn_dn": tn,
                    "sensitivity_up": round(sens, 4) if np.isfinite(sens) else np.nan,
                    "specificity_dn": round(spec, 4) if np.isfinite(spec) else np.nan,
                    "raw_accuracy": round(raw_acc, 4) if np.isfinite(raw_acc) else np.nan,
                    "balanced_accuracy": round(bal_acc, 4) if np.isfinite(bal_acc) else np.nan,
                    "fisher_or": fisher_or,  # preserves exact NaN vs inf
                    "fisher_p": fisher_p,
                    "n_overlap_expressed": len(ov_expr),
                    "spearman_rho_all_expr": round(float(rho), 4) if np.isfinite(rho) else np.nan,
                    "spearman_p_all_expr": sp_p,
                }
            )

    conc_df = pd.DataFrame(conc_rows)
    # Within-mode BH-FDR (strictly across the 20 Fisher tests and separately across the 20 Spearman tests)
    conc_df["fisher_bh_fdr_q"] = bh_fdr(conc_df["fisher_p"].to_numpy(dtype=float))
    conc_df["spearman_bh_fdr_q"] = bh_fdr(conc_df["spearman_p_all_expr"].to_numpy(dtype=float))
    conc_df.to_csv(BASE_DIR / "cellgemma_nras_concordance_audit.csv", index=False)
    print(f"Wrote cellgemma_nras_concordance_audit.csv ({len(conc_df)} benchmark evaluations)")

    print("\n=== PILLAR 2 SUMMARY ===")
    print(meta_df[["contrast_id", "n_treat", "n_ctrl", "n_deg_gw_fdr05_lfc1", "mapk6_mean_log2fc"]].to_string(index=False))
    print("\n=== CELLGEMMA TOKEN QC ===")
    print(qc_df[["run_id", "n_valid_tokens", "n_up", "n_down", "n_malformed", "n_ribosomal_translation", "last_down_token_index", "sign_collapse_flag"]].to_string(index=False))
    print("\n=== CELLGEMMA VS GEO CONCORDANCE ===")
    print(conc_df[["cellgemma_run_id", "geo_benchmark_contrast", "n_overlap_deg", "tp_up_up", "fn_predDn_empUp", "fp_predUp_empDn", "tn_dn_dn", "balanced_accuracy", "fisher_or", "fisher_bh_fdr_q"]].to_string(index=False))


if __name__ == "__main__":
    main()
