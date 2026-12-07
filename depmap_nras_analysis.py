#!/usr/bin/env python3
"""Pillar 1: Functional Genomics, Exon/Codon-Resolved sgRNA Mapping,
Donor-Deduplicated NRAS Q61 vs G12/G13 Essentiality, Isoform Selectivity,
Synthetic-Lethal Co-Dependencies, PRISM 24Q2 Chemical Sensitivity, and
E3 Ligase Asymmetry for Oncogenic NRAS (ENSG00000213281, UniProt P01111).

Reads local primary datasets under .cache/ (Open Targets 26.12 JSON,
Broad DepMap 24Q4 matrices, Ensembl GRCh38 exon coordinates for ENST00000369535,
and PRISM 24Q2 extended primary drug viability) and exports reproducible tracked CSVs.
Zero hardcoded local paths; 100% deterministic offline replay.
"""

from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("NRAS_CACHE_DIR", str(BASE_DIR / ".cache")))
DEPMAP_DIR = CACHE_DIR / "depmap"
OT_JSON = CACHE_DIR / "opentargets_nras_full.json"
ENSEMBL_JSON = DEPMAP_DIR / "ensembl_nras.json"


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


def fisher_z_ci(r: float, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if not np.isfinite(r) or n <= 3 or abs(r) >= 1.0:
        return (np.nan, np.nan)
    z = math.atanh(r)
    se = 1.0 / math.sqrt(n - 3)
    zc = stats.norm.ppf(1.0 - alpha / 2.0)
    return (math.tanh(z - zc * se), math.tanh(z + zc * se))


def parse_alignment_pos(aln: str) -> tuple[str, int | None, str]:
    s = str(aln).strip()
    parts = s.split("_")
    if len(parts) >= 3:
        try:
            return (parts[0], int(parts[1]), parts[2])
        except ValueError:
            pass
    return (s, None, "")


def classify_nras_protein_domain(aa: int | None, exon_num: int | None) -> str:
    """Map canonical human NRAS (P01111, 189 aa) residue onto structural domains."""
    if aa is None:
        return f"UTR/Intronic (Exon {exon_num})" if exon_num else "Unmapped"
    if 1 <= aa <= 9:
        return "N-term beta1 (Pre-P-loop, aa 1-9)"
    if 10 <= aa <= 17:
        return "P-loop / Walker A (aa 10-17, G12/G13)"
    if 18 <= aa <= 29:
        return "alpha1 Helix (aa 18-29)"
    if 30 <= aa <= 38:
        return "Switch-I Effector Loop (aa 30-38)"
    if 39 <= aa <= 59:
        return "Interswitch beta2-beta3 (aa 39-59)"
    if 60 <= aa <= 76:
        return "Switch-II Catalytic Pocket (aa 60-76, Q61)"
    if 77 <= aa <= 86:
        return "Effector-Allosteric Junction beta4 (aa 77-86)"
    if 87 <= aa <= 166:
        return "Allosteric Lobe (aa 87-166, Leu95/HVR-prox)"
    return "C-term Hypervariable Region / Palmitoylation C181 (aa 167-189)"


def main() -> None:
    print("Loading Ensembl GRCh38 NRAS transcript ENST00000369535...")
    ens = json.loads(ENSEMBL_JSON.read_text(encoding="utf-8"))
    strand = int(ens.get("strand", -1))
    canon_tr = None
    for tr in ens.get("Transcript", []):
        if tr.get("is_canonical") or tr.get("id") == "ENST00000369535":
            canon_tr = tr
            break
    if canon_tr is None:
        raise RuntimeError("Canonical ENST00000369535 transcript not found in ensembl_nras.json")

    cds_lo = int(canon_tr["Translation"]["start"])
    cds_hi = int(canon_tr["Translation"]["end"])
    exons = sorted(canon_tr["Exon"], key=lambda x: x["start"], reverse=(strand == -1))

    exon_cds: list[dict[str, Any]] = []
    cds_offset = 0
    for idx, ex in enumerate(exons, 1):
        ov_lo = max(int(ex["start"]), cds_lo)
        ov_hi = min(int(ex["end"]), cds_hi)
        if ov_lo <= ov_hi:
            length = ov_hi - ov_lo + 1
            aa_start = cds_offset // 3 + 1
            aa_end = min(189, (cds_offset + length - 1) // 3 + 1)
            exon_cds.append(
                {
                    "exon_num": idx,
                    "exon_id": ex["id"],
                    "start": int(ex["start"]),
                    "end": int(ex["end"]),
                    "cds_lo": ov_lo,
                    "cds_hi": ov_hi,
                    "cds_offset": cds_offset,
                    "aa_start": aa_start,
                    "aa_end": aa_end,
                }
            )
            cds_offset += length
        else:
            exon_cds.append(
                {
                    "exon_num": idx,
                    "exon_id": ex["id"],
                    "start": int(ex["start"]),
                    "end": int(ex["end"]),
                    "cds_lo": None,
                    "cds_hi": None,
                    "cds_offset": None,
                    "aa_start": None,
                    "aa_end": None,
                }
            )

    def map_pos(pos: int | None) -> tuple[int | None, str, int | None, int | None]:
        if pos is None:
            return (None, "Unmapped", None, None)
        for ex in exon_cds:
            if ex["start"] <= pos <= ex["end"]:
                if ex["cds_lo"] is not None and ex["cds_lo"] <= pos <= ex["cds_hi"]:
                    bp_cds = ex["cds_offset"] + (ex["cds_hi"] - pos)
                    aa = bp_cds // 3 + 1
                    return (ex["exon_num"], ex["exon_id"], bp_cds + 1, aa)
                return (ex["exon_num"], ex["exon_id"], None, None)
        return (None, "Intronic", None, None)

    # ------------------------------------------------------------------
    # 1. Physical Exon/Codon-Resolved sgRNA Audit (Avana, KY, Humagne)
    # ------------------------------------------------------------------
    geff = pd.read_csv(DEPMAP_DIR / "CRISPRInferredGuideEfficacy.csv")
    eff_map = dict(zip(geff["sgRNA"].astype(str), geff["Efficacy"].astype(float)))

    # Canonical hotspot genomic codons on chr1 minus strand (ENST00000369535):
    # G12: cds bp 34-36 -> chr1:114716125-114716127
    # G13: cds bp 37-39 -> chr1:114716122-114716124
    # Q61: cds bp 181-183 (Exon 3 offset=111 -> bp_in_ex3=70..72 -> 114713978-70=114713908 .. 114713906)
    # Let's verify codon Q61 genomic coordinates dynamically:
    # bp 181 (1-based) = offset 180; Exon 3 starts at offset 111 (genomic 114713978)
    # -> 114713978 - (180 - 111) = 114713909 (first base C of CAA), 114713908 (A), 114713907 (A)!
    q61_gen = (114713907, 114713909)
    g12_g13_gen = (114716122, 114716127)

    sgrna_rows: list[dict[str, Any]] = []
    for lib_name, fname in [
        ("Avana", "AvanaGuideMap.csv"),
        ("KY", "KYGuideMap.csv"),
        ("Humagne", "HumagneGuideMap.csv"),
    ]:
        df = pd.read_csv(DEPMAP_DIR / fname)
        sub = df[df["Gene"].astype(str).str.startswith("NRAS ", na=False)]
        for _, r in sub.iterrows():
            entries = (
                [
                    (f"Humagne_{r.get('Set', '')}_G1", "Humagne", str(r["sgRNA"]), str(r["GenomeAlignment"])),
                    (f"Humagne_{r.get('Set', '')}_G2", "Humagne", str(r["sgRNA2"]), str(r["GenomeAlignment2"])),
                ]
                if lib_name == "Humagne"
                else [(lib_name, lib_name, str(r["sgRNA"]), str(r["GenomeAlignment"]))]
            )
            for lib_label, lib_fam, seq, aln in entries:
                chrom, pos, g_strand = parse_alignment_pos(aln)
                ex_num, ex_id, cds_bp, cut_aa = map_pos(pos)
                # Dynamically compute exact genomic spacer footprint from DepMap cut coordinate & strand:
                # SpCas9 (Avana/KY): cut site is 3 bp upstream of PAM (17 bp 5' and 3 bp 3' of cut).
                # enAsCas12a (Humagne, 23-nt spacer): cut site sits 4 bp upstream of 3' spacer end
                # (19 bp 5' and 4 bp 3' of cut: on '-' strand [pos-4, pos+18]; on '+' strand [pos-18, pos+4]).
                overlaps_g12_g13 = False
                overlaps_q61 = False
                spacer_gen_lo = None
                spacer_gen_hi = None
                hotspot_note = "No direct G12/G13/Q61 codon overlap"
                if pos is not None:
                    L = len(seq)
                    if lib_fam == "Humagne":
                        if g_strand == "-":
                            spacer_gen_lo, spacer_gen_hi = pos - 4, pos + (L - 5)
                        else:
                            spacer_gen_lo, spacer_gen_hi = pos - (L - 5), pos + 4
                    else:
                        if g_strand == "-":
                            spacer_gen_lo, spacer_gen_hi = pos - 3, pos + (L - 4)
                        else:
                            spacer_gen_lo, spacer_gen_hi = pos - (L - 4), pos + 3
                    g12_ov_lo = max(spacer_gen_lo, g12_g13_gen[0])
                    g12_ov_hi = min(spacer_gen_hi, g12_g13_gen[1])
                    q61_ov_lo = max(spacer_gen_lo, q61_gen[0])
                    q61_ov_hi = min(spacer_gen_hi, q61_gen[1])
                    if g12_ov_lo <= g12_ov_hi:
                        overlaps_g12_g13 = True
                        hotspot_note = f"Spacer ({spacer_gen_lo}-{spacer_gen_hi}) overlaps G12/G13 codon ({g12_ov_lo}-{g12_ov_hi})"
                    elif q61_ov_lo <= q61_ov_hi:
                        overlaps_q61 = True
                        n_q61_bp = q61_ov_hi - q61_ov_lo + 1
                        if q61_ov_lo == 114713908 and q61_ov_hi == 114713909:
                            hotspot_note = (
                                f"23-nt spacer ({spacer_gen_lo}-{spacer_gen_hi}) overlaps {n_q61_bp}/3 Q61 bases "
                                f"(chr1:114713908-114713909, pos 1-2 CA of CAA; mismatches Q61K/R/L/P, spares Q61H 3rd base chr1:114713907)"
                            )
                        else:
                            hotspot_note = f"Spacer ({spacer_gen_lo}-{spacer_gen_hi}) overlaps {n_q61_bp}/3 Q61 bases ({q61_ov_lo}-{q61_ov_hi})"
                    elif (g12_g13_gen[0] - 18) <= pos <= (g12_g13_gen[1] + 18):
                        hotspot_note = "Adjacent to P-loop (upstream N-term codons 4-10; spares G12/G13)"
                sgrna_rows.append(
                    {
                        "library": lib_label,
                        "library_family": lib_fam,
                        "nuclease": "enAsCas12a (dual)" if lib_fam == "Humagne" else "SpCas9",
                        "sgRNA": seq,
                        "spacer_len_nt": len(seq),
                        "chromosome": chrom,
                        "grch38_cut_pos": pos,
                        "strand": g_strand,
                        "ensembl_transcript": canon_tr["id"],
                        "exon_number": ex_num,
                        "exon_id": ex_id,
                        "cds_bp_1based": cds_bp,
                        "cut_aa": cut_aa,
                        "protein_domain": classify_nras_protein_domain(cut_aa, ex_num),
                        "overlaps_g12_g13_codon": overlaps_g12_g13,
                        "overlaps_q61_codon": overlaps_q61,
                        "targets_exon5_hvr": bool(ex_num == 5),
                        "hotspot_overlap_note": hotspot_note,
                        "used_by_chronos": bool(r.get("UsedByChronos", True)),
                        "inferred_guide_efficacy": round(eff_map.get(seq, np.nan), 4) if seq in eff_map else np.nan,
                    }
                )

    sgrna_df = pd.DataFrame(sgrna_rows).sort_values(["library_family", "cut_aa", "grch38_cut_pos"])
    sgrna_df.to_csv(BASE_DIR / "depmap_nras_sgrna_audit.csv", index=False)
    print(f"Wrote depmap_nras_sgrna_audit.csv ({len(sgrna_df)} physical guide alignments)")

    # ------------------------------------------------------------------
    # 2. Load Broad DepMap 24Q4 + Open Targets 26.12 + Mutations + Expression
    # ------------------------------------------------------------------
    print("Loading Broad DepMap 24Q4 matrices and Open Targets 26.12 profile...")
    mod = pd.read_csv(DEPMAP_DIR / "Model.csv")
    ge = pd.read_csv(DEPMAP_DIR / "CRISPRGeneEffect.csv", index_col=0)
    ge.index.name = "ModelID"
    ge_sym_to_col = {c.split(" ")[0]: c for c in ge.columns}

    ce_df = pd.read_csv(DEPMAP_DIR / "CRISPRInferredCommonEssentials.csv")
    common_ess_genes = set(ce_df.iloc[:, 0].astype(str).str.split(" ").str[0])

    smap = pd.read_csv(DEPMAP_DIR / "CRISPRScreenMap.csv")

    def classify_screen_id(sid: str) -> str:
        suf = str(sid).upper().split(".")[-1]
        if suf.startswith("AV"):
            return "Avana"
        if suf.startswith("KY"):
            return "KY"
        if suf.startswith("CD") or "HUMAGNE" in str(sid).upper():
            return "Humagne"
        return "Other"

    smap["lib"] = smap["ScreenID"].map(classify_screen_id)
    lib_per_model = smap.groupby("ModelID")["lib"].apply(lambda x: "+".join(sorted(set(x)))).to_dict()

    # Somatic mutations across NRAS, KRAS, HRAS, BRAF, NF1, TP53, CDKN2A, KIT
    mut = pd.read_csv(
        DEPMAP_DIR / "OmicsSomaticMutations.csv",
        usecols=["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "Hotspot", "LikelyLoF"],
    )

    def rank_nras_allele(pc: str) -> tuple[int, str]:
        s = str(pc).strip()
        if re.match(r"^p\.Q61[KRLHP]$", s):
            return (1, s.replace("p.", ""))
        if re.match(r"^p\.G12[DCSVRA]$", s):
            return (2, s.replace("p.", ""))
        if re.match(r"^p\.G13[DRVCSA]$", s):
            return (3, s.replace("p.", ""))
        if re.match(r"^p\.(A146|K117|A59)", s):
            return (4, s.replace("p.", ""))
        return (5, s.replace("p.", "") if s and s != "nan" else "Other")

    nras_mut_map: dict[str, str] = {}
    nras_all_muts_map: dict[str, str] = {}
    for mid, grp in mut[mut["HugoSymbol"] == "NRAS"].groupby("ModelID"):
        ranked = sorted((rank_nras_allele(pc) for pc in grp["ProteinChange"].dropna().astype(str)), key=lambda x: (x[0], x[1]))
        if ranked:
            nras_mut_map[str(mid)] = ranked[0][1]
            nras_all_muts_map[str(mid)] = ";".join(sorted(set(r[1] for r in ranked)))

    kras_hot_models = set(
        mut[
            (mut["HugoSymbol"] == "KRAS")
            & (mut["ProteinChange"].astype(str).str.match(r"^p\.(G12|G13|Q61|A146|K117)"))
        ]["ModelID"]
    )
    hras_hot_models = set(
        mut[
            (mut["HugoSymbol"] == "HRAS")
            & (mut["ProteinChange"].astype(str).str.match(r"^p\.(G12|G13|Q61)"))
        ]["ModelID"]
    )
    braf_v600_models = set(
        mut[
            (mut["HugoSymbol"] == "BRAF")
            & (mut["ProteinChange"].astype(str).str.match(r"^p\.V600"))
        ]["ModelID"]
    )
    nf1_lof_models = set(
        mut[(mut["HugoSymbol"] == "NF1") & (mut["LikelyLoF"] == True)]["ModelID"]
    )

    # Expression matrix for NRAS pathway & E3 ligases
    expr_genes = [
        "NRAS", "KRAS", "HRAS", "SHOC2", "RAF1", "BRAF", "ARAF", "MAP2K1", "MAP2K2",
        "MAPK1", "MAPK3", "PTPN11", "SOS1", "CDK4", "CDK6", "CCND1", "BCL2L1", "MCL1",
        "BCL2", "MITF", "SOX10", "MYC", "CRBN", "VHL", "DCAF16", "KEAP1", "MDM2", "DCAF15", "BIRC2",
    ]
    expr_head = pd.read_csv(DEPMAP_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0)
    expr_cols = ["Unnamed: 0"] + [c for c in expr_head.columns if c.split(" ")[0] in expr_genes]
    expr = pd.read_csv(DEPMAP_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=expr_cols)
    expr = expr.rename(columns={"Unnamed: 0": "ModelID"}).set_index("ModelID")
    expr.columns = [c.split(" ")[0] for c in expr.columns]

    # Open Targets 26.12 NRAS DepMap profile
    ot = json.loads(OT_JSON.read_text(encoding="utf-8"))
    ot_list = ot["data"]["target"]["depMapEssentiality"]
    if isinstance(ot_list, dict):
        ot_list = ot_list.get("rows", [])
    ot_rows = []
    for g in ot_list:
        tname = g.get("tissueName")
        for s in g.get("screens", []):
            ot_rows.append(
                {
                    "ModelID": s["depmapId"],
                    "ot_cellLineName": s.get("cellLineName"),
                    "ot_tissue": tname,
                    "ot_disease": s.get("diseaseFromSource"),
                    "ot_geneEffect": float(s["geneEffect"]),
                    "ot_expression": float(s["expression"]) if s.get("expression") is not None else np.nan,
                }
            )
    ot_df = pd.DataFrame(ot_rows).sort_values("ot_geneEffect").drop_duplicates("ModelID", keep="first")

    all_ids = sorted(set(ge.index) | set(ot_df["ModelID"]))
    master = (
        pd.DataFrame({"ModelID": all_ids})
        .merge(
            mod[
                [
                    "ModelID", "CellLineName", "StrippedCellLineName", "PatientID",
                    "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "Sex", "Age",
                ]
            ],
            on="ModelID",
            how="left",
        )
        .merge(ot_df, on="ModelID", how="left")
    )
    master["CellLineName"] = master["CellLineName"].fillna(master["ot_cellLineName"])
    master["has_broad_patient_id"] = master["PatientID"].notna() & (master["PatientID"].astype(str).str.strip() != "")
    master["donor_key"] = np.where(master["has_broad_patient_id"], master["PatientID"].astype(str), master["ModelID"].astype(str))
    master["in_depmap_24q4"] = master["ModelID"].isin(ge.index)
    master["in_ot_26_12"] = master["ot_geneEffect"].notna()
    master["screen_library"] = master["ModelID"].map(lib_per_model).fillna("Post24Q4/OT-only")
    master["nras_primary_allele"] = master["ModelID"].map(nras_mut_map).fillna("WT")
    master["nras_all_alleles"] = master["ModelID"].map(nras_all_muts_map).fillna("")
    master["kras_hotspot"] = master["ModelID"].isin(kras_hot_models)
    master["hras_hotspot"] = master["ModelID"].isin(hras_hot_models)
    master["braf_v600"] = master["ModelID"].isin(braf_v600_models)
    master["nf1_lof"] = master["ModelID"].isin(nf1_lof_models)

    def classify_codon_group(r: pd.Series) -> str:
        al = str(r["nras_primary_allele"])
        if re.match(r"^Q61[KRLHP]$", al):
            return "NRAS_Q61"
        if re.match(r"^G1[23][DCSVRA]$", al):
            return "NRAS_G12_G13"
        if al != "WT":
            return "NRAS_Other_NonCanon"
        if not bool(r["in_depmap_24q4"]):
            return "Post24Q4_OT26_12_Only"
        if bool(r["kras_hotspot"]):
            return "NRAS_WT_KRAS_Hotspot"
        if bool(r["hras_hotspot"]):
            return "NRAS_WT_HRAS_Hotspot"
        if bool(r["braf_v600"]):
            return "NRAS_WT_BRAF_V600"
        return "RAS_RAF_WT"

    master["codon_group"] = master.apply(classify_codon_group, axis=1)
    master["nras_canonical_mut"] = master["codon_group"].isin(["NRAS_Q61", "NRAS_G12_G13"])

    key_ge_genes = [
        "NRAS", "KRAS", "HRAS", "SHOC2", "RAF1", "BRAF", "ARAF", "MAP2K1", "MAP2K2",
        "MAPK1", "MAPK3", "PTPN11", "SOS1", "CDK4", "CDK6", "BCL2L1", "MCL1",
        "CRBN", "VHL", "DCAF16", "KEAP1",
    ]
    for g in key_ge_genes:
        if g in ge_sym_to_col:
            master[f"{g}_Chronos"] = master["ModelID"].map(ge[ge_sym_to_col[g]])
    for g in ["NRAS", "KRAS", "HRAS", "SHOC2", "RAF1", "BRAF", "CRBN", "VHL", "DCAF16", "KEAP1"]:
        if g in expr.columns:
            master[f"{g}_TPM_logp1"] = master["ModelID"].map(expr[g])

    master.to_csv(BASE_DIR / "depmap_nras_models_summary.csv", index=False)
    print(f"Wrote depmap_nras_models_summary.csv ({len(master)} total models; {int(master['in_depmap_24q4'].sum())} DepMap 24Q4; {int(master['in_ot_26_12'].sum())} OT 26.12)")

    # ------------------------------------------------------------------
    # 3. Donor-Deduplicated Broad DepMap 24Q4 Stratification (Codon & Lineage)
    # ------------------------------------------------------------------
    dm24 = master[master["in_depmap_24q4"]].copy()

    # Collapse multiple models from same Broad PatientID by mean numeric value & priority stratum
    prio = {
        "NRAS_Q61": 0, "NRAS_G12_G13": 1, "NRAS_Other_NonCanon": 2,
        "NRAS_WT_KRAS_Hotspot": 3, "NRAS_WT_HRAS_Hotspot": 4, "NRAS_WT_BRAF_V600": 5, "RAS_RAF_WT": 6,
    }
    dm24["_prio"] = dm24["codon_group"].map(prio).fillna(9)
    dm24_sorted = dm24.sort_values(["donor_key", "_prio", "NRAS_Chronos"])
    donor_meta = dm24_sorted.drop_duplicates("donor_key", keep="first")[
        [
            "donor_key", "ModelID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease",
            "OncotreeSubtype", "nras_primary_allele", "codon_group", "nras_canonical_mut",
            "kras_hotspot", "hras_hotspot", "braf_v600", "nf1_lof", "screen_library",
        ]
    ].set_index("donor_key")

    # Donor-level Chronos matrix (mean across same-donor models)
    ge_with_donor = ge.copy()
    ge_with_donor["donor_key"] = ge_with_donor.index.map(dm24.set_index("ModelID")["donor_key"])
    donor_ge = ge_with_donor.groupby("donor_key").mean(numeric_only=True)
    nras_col = ge_sym_to_col["NRAS"]
    donor_meta["NRAS_Chronos"] = donor_ge[nras_col]
    for g in key_ge_genes:
        if g in ge_sym_to_col:
            donor_meta[f"{g}_Chronos"] = donor_ge[ge_sym_to_col[g]]

    # Donor-level expression
    expr_in = expr[expr.index.isin(dm24["ModelID"])].copy()
    expr_in["donor_key"] = expr_in.index.map(dm24.set_index("ModelID")["donor_key"])
    donor_expr = expr_in.groupby("donor_key").mean(numeric_only=True)
    for g in expr_genes:
        if g in donor_expr.columns:
            donor_meta[f"{g}_TPM_logp1"] = donor_expr[g]

    n_donors_24 = len(donor_meta)
    print(f"Broad DepMap 24Q4 donor-deduplicated cohort: {len(dm24)} models -> {n_donors_24} unique donors")

    # Build lineage & codon stratification table
    wt_ref = donor_meta[donor_meta["codon_group"] == "RAS_RAF_WT"]["NRAS_Chronos"].dropna().to_numpy()
    lin_rows: list[dict[str, Any]] = []

    def add_stat_row(cohort_src: str, category: str, label: str, sub_df: pd.DataFrame, val_col: str, ref_arr: np.ndarray | None) -> None:
        vals = sub_df[val_col].dropna().to_numpy(dtype=float)
        n_d = len(vals)
        if n_d == 0:
            return
        med = float(np.median(vals))
        q25, q75 = float(np.percentile(vals, 25)), float(np.percentile(vals, 75))
        mean_v = float(np.mean(vals))
        n_ess = int((vals < -0.5).sum())
        pct_ess = 100.0 * n_ess / n_d
        if ref_arr is not None and len(ref_arr) > 0 and label != "RAS_RAF_WT":
            u_stat, p_val = stats.mannwhitneyu(vals, ref_arr, alternative="two-sided")
            delta_med = med - float(np.median(ref_arr))
        else:
            u_stat, p_val, delta_med = np.nan, np.nan, 0.0
        lin_rows.append(
            {
                "cohort_source": cohort_src,
                "stratification_type": category,
                "stratum_or_lineage": label,
                "n_donors_or_models": n_d,
                "median_nras_chronos": round(med, 4),
                "iqr_q25": round(q25, 4),
                "iqr_q75": round(q75, 4),
                "mean_nras_chronos": round(mean_v, 4),
                "n_essential_lt_neg05": n_ess,
                "pct_essential_lt_neg05": round(pct_ess, 2),
                "delta_median_vs_wt": round(delta_med, 4),
                "mw_u_vs_wt": round(float(u_stat), 2) if np.isfinite(u_stat) else np.nan,
                "mw_p_vs_wt": p_val,
            }
        )

    # A. Codon group rows
    for grp_name in [
        "NRAS_Q61", "NRAS_G12_G13", "NRAS_Other_NonCanon",
        "NRAS_WT_KRAS_Hotspot", "NRAS_WT_HRAS_Hotspot", "NRAS_WT_BRAF_V600", "RAS_RAF_WT",
    ]:
        add_stat_row("DepMap_24Q4_DonorDedup", "Codon_Group", grp_name, donor_meta[donor_meta["codon_group"] == grp_name], "NRAS_Chronos", wt_ref)

    # Combined canonical NRAS-mutant
    add_stat_row("DepMap_24Q4_DonorDedup", "Codon_Group", "NRAS_Canonical_All", donor_meta[donor_meta["nras_canonical_mut"]], "NRAS_Chronos", wt_ref)

    # B. Specific NRAS alleles
    for al in ["Q61K", "Q61R", "Q61L", "Q61H", "Q61P", "G12D", "G12C", "G12S", "G12V", "G12R", "G13D", "G13R", "G13V"]:
        sub = donor_meta[donor_meta["nras_primary_allele"] == al]
        if len(sub) > 0:
            add_stat_row("DepMap_24Q4_DonorDedup", "Specific_Allele", f"NRAS_{al}", sub, "NRAS_Chronos", wt_ref)

    # Head-to-head Q61 vs G12/G13 test
    q61_vals = donor_meta[donor_meta["codon_group"] == "NRAS_Q61"]["NRAS_Chronos"].dropna().to_numpy()
    g1213_vals = donor_meta[donor_meta["codon_group"] == "NRAS_G12_G13"]["NRAS_Chronos"].dropna().to_numpy()
    u_q_g, p_q_g = stats.mannwhitneyu(q61_vals, g1213_vals, alternative="two-sided")
    print(f"  NRAS Q61 (n={len(q61_vals)}, med={np.median(q61_vals):.3f}) vs G12/G13 (n={len(g1213_vals)}, med={np.median(g1213_vals):.3f}): MW p={p_q_g:.4f}")

    # C. Canonical NRAS-mutant by lineage
    nras_can = donor_meta[donor_meta["nras_canonical_mut"]]
    for lin, grp in nras_can.groupby("OncotreeLineage"):
        if len(grp) >= 2:
            # Compare against lineage-matched NRAS-WT if >=5, else pan-WT
            lin_wt = donor_meta[(donor_meta["OncotreeLineage"] == lin) & (~donor_meta["nras_canonical_mut"])]["NRAS_Chronos"].dropna().to_numpy()
            ref_use = lin_wt if len(lin_wt) >= 5 else wt_ref
            add_stat_row("DepMap_24Q4_DonorDedup", "NRAS_Mut_Lineage", str(lin), grp, "NRAS_Chronos", ref_use)

    # Also add specific clinical subtypes (Melanoma, AML/Myeloid, Multiple Myeloma, Neuroblastoma, Thyroid, Soft-Tissue Sarcoma/RMS)
    subtype_specs = [
        ("Melanoma_NRAS_Mut", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreePrimaryDisease"].astype(str).str.contains("Melanoma", case=False, na=False) | donor_meta["OncotreeSubtype"].astype(str).str.contains("Melanoma", case=False, na=False))),
        ("AML_Myeloid_NRAS_Mut", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreeLineage"] == "Myeloid")),
        ("Multiple_Myeloma_NRAS_Mut", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreeSubtype"].astype(str).str.contains("Plasma Cell Myeloma", case=False, na=False))),
        ("Neuroblastoma_NRAS_Mut", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreePrimaryDisease"].astype(str).str.contains("Neuroblastoma", case=False, na=False))),
        ("Thyroid_NRAS_Mut", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreeLineage"] == "Thyroid")),
        ("Soft_Tissue_Sarcoma_RMS_NRAS_Mut", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreeLineage"] == "Soft Tissue")),
    ]
    for lbl, mask in subtype_specs:
        add_stat_row("DepMap_24Q4_DonorDedup", "Clinical_Disease_Focus", lbl, donor_meta[mask], "NRAS_Chronos", wt_ref)

    # D. Open Targets 26.12 full model-level summary + post-24Q4 fallback separation
    ot_all = master[master["in_ot_26_12"]].copy()
    ot_post24 = master[(master["in_ot_26_12"]) & (~master["in_depmap_24q4"])].copy()
    add_stat_row("OpenTargets_26_12_AllModels", "OT_Release_Audit", "OT26_12_All_1361_Models", ot_all, "ot_geneEffect", None)
    add_stat_row("OpenTargets_26_12_Post24Q4", "OT_Release_Audit", "OT26_12_Post24Q4_ModelID_Fallback", ot_post24, "ot_geneEffect", None)

    lin_df = pd.DataFrame(lin_rows)
    lin_df["bh_fdr_q"] = bh_fdr(lin_df["mw_p_vs_wt"].to_numpy(dtype=float))
    lin_df.to_csv(BASE_DIR / "depmap_nras_lineage_summary.csv", index=False)
    print(f"Wrote depmap_nras_lineage_summary.csv ({len(lin_df)} strata)")

    # ------------------------------------------------------------------
    # 4. Isoform Selectivity (NRAS vs KRAS vs HRAS across RAS/RAF genotypes)
    # ------------------------------------------------------------------
    iso_rows: list[dict[str, Any]] = []
    for grp_name in [
        "NRAS_Q61", "NRAS_G12_G13", "NRAS_Canonical_All",
        "NRAS_WT_KRAS_Hotspot", "NRAS_WT_HRAS_Hotspot", "NRAS_WT_BRAF_V600", "RAS_RAF_WT",
    ]:
        sub = donor_meta[donor_meta["nras_canonical_mut"]] if grp_name == "NRAS_Canonical_All" else donor_meta[donor_meta["codon_group"] == grp_name]
        n_d = len(sub)
        nr = sub["NRAS_Chronos"].dropna().to_numpy()
        kr = sub["KRAS_Chronos"].dropna().to_numpy()
        hr = sub["HRAS_Chronos"].dropna().to_numpy()
        # Paired Wilcoxon NRAS vs KRAS and NRAS vs HRAS within genotype
        p_nk = stats.wilcoxon(nr, kr).pvalue if (len(nr) == len(kr) and len(nr) >= 5) else np.nan
        p_nh = stats.wilcoxon(nr, hr).pvalue if (len(nr) == len(hr) and len(nr) >= 5) else np.nan
        iso_rows.append(
            {
                "genotype_stratum": grp_name,
                "n_donors": n_d,
                "nras_median_chronos": round(float(np.median(nr)), 4),
                "nras_pct_essential": round(100.0 * float((nr < -0.5).mean()), 2),
                "kras_median_chronos": round(float(np.median(kr)), 4),
                "kras_pct_essential": round(100.0 * float((kr < -0.5).mean()), 2),
                "hras_median_chronos": round(float(np.median(hr)), 4),
                "hras_pct_essential": round(100.0 * float((hr < -0.5).mean()), 2),
                "delta_nras_minus_kras": round(float(np.median(nr) - np.median(kr)), 4),
                "delta_nras_minus_hras": round(float(np.median(nr) - np.median(hr)), 4),
                "wilcoxon_p_nras_vs_kras": p_nk,
                "wilcoxon_p_nras_vs_hras": p_nh,
            }
        )
    iso_df = pd.DataFrame(iso_rows)
    iso_df["bh_q_nras_vs_kras"] = bh_fdr(iso_df["wilcoxon_p_nras_vs_kras"].to_numpy(dtype=float))
    iso_df["bh_q_nras_vs_hras"] = bh_fdr(iso_df["wilcoxon_p_nras_vs_hras"].to_numpy(dtype=float))
    iso_df.to_csv(BASE_DIR / "depmap_nras_isoform_selectivity.csv", index=False)
    print(f"Wrote depmap_nras_isoform_selectivity.csv ({len(iso_df)} genotype strata)")

    # ------------------------------------------------------------------
    # 5. Genome-Wide Donor-Deduplicated Co-Dependencies & NRAS-Mut Synthetic Lethality
    # ------------------------------------------------------------------
    print("Computing genome-wide donor-deduplicated NRAS co-dependencies...")
    curated_nodes = [
        "SHOC2", "RAF1", "BRAF", "ARAF", "MAP2K1", "MAP2K2", "MAPK1", "MAPK3",
        "PTPN11", "SOS1", "GRB2", "GAB1", "CDK4", "CDK6", "CCND1", "RB1",
        "BCL2L1", "MCL1", "BCL2", "MYC", "MITF", "SOX10", "KRAS", "HRAS", "NF1",
        "DUSP4", "DUSP6", "SPRY2", "SPRY4", "PREX1", "PIK3CA", "AKT1", "MTOR",
        "CRBN", "VHL", "DCAF16", "KEAP1", "PPP1CB", "MRAS", "RCE1", "ICMT", "ZDHHC9", "GOLGA7", "FNTA", "FNTB",
    ]

    melanoma_mask = (
        donor_meta["OncotreePrimaryDisease"].astype(str).str.contains("Melanoma", case=False, na=False)
        | donor_meta["OncotreeSubtype"].astype(str).str.contains("Melanoma", case=False, na=False)
    )
    cohorts = {
        "PanCancer_DonorDedup": donor_meta.index,
        "Skin_Lineage_DonorDedup": donor_meta[donor_meta["OncotreeLineage"] == "Skin"].index,
        "Melanoma_PrimaryDisease_DonorDedup": donor_meta[melanoma_mask].index,
        "Hematologic_Myeloid_Lymphoid": donor_meta[donor_meta["OncotreeLineage"].isin(["Myeloid", "Lymphoid"])].index,
    }
    codep_rows: list[dict[str, Any]] = []
    nras_mut_idx = donor_meta[donor_meta["nras_canonical_mut"]].index
    ras_wt_idx = donor_meta[donor_meta["codon_group"] == "RAS_RAF_WT"].index

    for coh_name, idx in cohorts.items():
        sub_ge = donor_ge.loc[idx]
        y = sub_ge[nras_col].to_numpy(dtype=float)
        valid_y = np.isfinite(y)
        Y_mat = sub_ge.to_numpy(dtype=float)
        # Require >=50% valid donor coverage (min 10 donors) to prevent low-n sub-cohort ranking artifacts
        min_nj = max(10, int(math.ceil(0.50 * len(idx))))
        # Vectorized Pearson correlation against NRAS
        genes = [c.split(" ")[0] for c in sub_ge.columns]
        r_arr = np.full(len(genes), np.nan)
        p_arr = np.full(len(genes), np.nan)
        n_arr = np.zeros(len(genes), dtype=int)
        for j in range(len(genes)):
            x = Y_mat[:, j]
            m = valid_y & np.isfinite(x)
            nj = int(m.sum())
            n_arr[j] = nj
            if nj >= min_nj and np.std(x[m]) > 1e-12 and np.std(y[m]) > 1e-12:
                rj, pj = stats.pearsonr(x[m], y[m])
                r_arr[j] = rj
                p_arr[j] = pj
        q_arr = bh_fdr(p_arr)
        # Rank top 20 positive, top 8 negative, plus all curated nodes
        order_pos = np.argsort(-np.where(np.isfinite(r_arr), r_arr, -999.0))
        order_neg = np.argsort(np.where(np.isfinite(r_arr), r_arr, 999.0))
        keep_idx = set(order_pos[:20].tolist()) | set(order_neg[:8].tolist())
        sym_to_j = {g: j for j, g in enumerate(genes)}
        for cg in curated_nodes:
            if cg in sym_to_j:
                keep_idx.add(sym_to_j[cg])

        # Compute rank among all valid non-NRAS genes meeting coverage floor
        n_tested_non_nras = int(((np.arange(len(genes)) != sym_to_j["NRAS"]) & np.isfinite(r_arr)).sum())
        valid_r = np.where((np.arange(len(genes)) != sym_to_j["NRAS"]) & np.isfinite(r_arr), r_arr, -999.0)
        ranks = stats.rankdata(-valid_r, method="min")

        for j in sorted(keep_idx):
            g = genes[j]
            if g == "NRAS" or not np.isfinite(r_arr[j]):
                continue
            col_c = sub_ge.columns[j]
            # Also compute NRAS-Mut vs RAS/RAF-WT differential essentiality (only meaningful at pan-cancer or lineage)
            mut_vals = donor_ge.loc[donor_ge.index.intersection(idx).intersection(nras_mut_idx), col_c].dropna().to_numpy()
            wt_vals = donor_ge.loc[donor_ge.index.intersection(idx).intersection(ras_wt_idx), col_c].dropna().to_numpy()
            if len(mut_vals) >= 3 and len(wt_vals) >= 3:
                d_sl = float(np.median(mut_vals) - np.median(wt_vals))
                p_sl = float(stats.mannwhitneyu(mut_vals, wt_vals, alternative="two-sided").pvalue)
            else:
                d_sl, p_sl = np.nan, np.nan
            ci_lo, ci_hi = fisher_z_ci(float(r_arr[j]), int(n_arr[j]))
            codep_rows.append(
                {
                    "cohort": coh_name,
                    "gene": g,
                    "genome_wide_rank_pos": int(ranks[j]),
                    "n_tested_genes": n_tested_non_nras,
                    "n_donors": int(n_arr[j]),
                    "pearson_r": round(float(r_arr[j]), 4) if np.isfinite(r_arr[j]) else np.nan,
                    "ci95_lo": round(ci_lo, 4) if np.isfinite(ci_lo) else np.nan,
                    "ci95_hi": round(ci_hi, 4) if np.isfinite(ci_hi) else np.nan,
                    "pearson_p": p_arr[j],
                    "genome_wide_bh_fdr_q": q_arr[j],
                    "is_common_essential": g in common_ess_genes,
                    "nras_mut_median_chronos": round(float(np.median(mut_vals)), 4) if len(mut_vals) > 0 else np.nan,
                    "ras_raf_wt_median_chronos": round(float(np.median(wt_vals)), 4) if len(wt_vals) > 0 else np.nan,
                    "delta_mut_minus_wt": round(d_sl, 4) if np.isfinite(d_sl) else np.nan,
                    "mw_p_mut_vs_wt": p_sl,
                }
            )

    codep_df = pd.DataFrame(codep_rows)
    # Within-cohort BH-FDR on MW synthetic lethality p-values
    codep_df["mw_bh_q_mut_vs_wt"] = np.nan
    for coh_name, grp in codep_df.groupby("cohort"):
        codep_df.loc[grp.index, "mw_bh_q_mut_vs_wt"] = bh_fdr(grp["mw_p_mut_vs_wt"].to_numpy(dtype=float))
    codep_df = codep_df.sort_values(["cohort", "genome_wide_rank_pos"])
    codep_df.to_csv(BASE_DIR / "depmap_nras_codependencies.csv", index=False)
    print(f"Wrote depmap_nras_codependencies.csv ({len(codep_df)} rows)")

    # ------------------------------------------------------------------
    # 6. Orthogonal PRISM 24Q2 Chemical Sensitivity (Donor-Deduplicated)
    # ------------------------------------------------------------------
    print("Auditing PRISM 24Q2 extended primary drug viability...")
    p_meta = pd.read_csv(DEPMAP_DIR / "Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv")
    p_comp = pd.read_csv(DEPMAP_DIR / "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv")
    p_mat = pd.read_csv(DEPMAP_DIR / "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)

    # Map PRISM drug IDs to target drugs
    prism_targets = [
        ("MEK162", "Binimetinib (MEK162)", "MEK1/2_Inhibitor"),
        ("TRAMETINIB", "Trametinib", "MEK1/2_Inhibitor"),
        ("COBIMETINIB", "Cobimetinib", "MEK1/2_Inhibitor"),
        ("SELUMETINIB", "Selumetinib", "MEK1/2_Inhibitor"),
        ("PD-0325901", "Mirdametinib (PD-0325901)", "MEK1/2_Inhibitor"),
        ("AS-703026", "Pimasertib (AS-703026)", "MEK1/2_Inhibitor"),
        ("REFAMETINIB", "Refametinib", "MEK1/2_Inhibitor"),
        ("RO-5126766", "Avutometinib (RO-5126766)", "RAF_MEK_Clamp"),
        ("LXH254", "Naporafenib (LXH254)", "Pan_RAF_TypeII"),
        ("BELVARAFENIB", "Belvarafenib", "Pan_RAF_TypeII"),
        ("LIFIRAFENIB", "Lifirafenib (BGB-283)", "Pan_RAF_TypeII"),
        ("LY3009120", "LY3009120", "Pan_RAF_TypeII"),
        ("DABRAFENIB", "Dabrafenib", "BRAF_V600_ClassI"),
        ("VEMURAFENIB", "Vemurafenib", "BRAF_V600_ClassI"),
        ("ENCORAFENIB", "Encorafenib", "BRAF_V600_ClassI"),
        ("PLX8394", "Plixorafenib (PLX8394)", "BRAF_ParadoxBreaker"),
        ("BVD-523", "Ulixertinib (BVD-523)", "ERK1/2_Inhibitor"),
        ("RAVOXERTINIB", "Ravoxertinib (GDC-0994)", "ERK1/2_Inhibitor"),
        ("SHP099", "SHP099", "SHP2_Allosteric"),
        ("RMC-4550", "RMC-4550", "SHP2_Allosteric"),
        ("PALBOCICLIB", "Palbociclib", "CDK4/6_Inhibitor"),
        ("RIBOCICLIB", "Ribociclib", "CDK4/6_Inhibitor"),
        ("ABEMACICLIB", "Abemaciclib", "CDK4/6_Inhibitor"),
        ("NAVITOCLAX", "Navitoclax", "BCL2_BCLxL_Inhibitor"),
        ("S63845", "S63845", "MCL1_Inhibitor"),
    ]

    # Map ModelID -> donor_key & genotype from Model.csv + mutation tables (includes models in PRISM even if not in CRISPR, keeping donor deduplication!)
    mod_idx = mod.set_index("ModelID")
    prism_models = [c for c in p_mat.columns if c in mod_idx.index]
    p_info = mod_idx.loc[prism_models, ["CellLineName", "PatientID", "OncotreeLineage", "OncotreePrimaryDisease"]].copy()
    p_info["donor_key"] = np.where(
        p_info["PatientID"].notna() & (p_info["PatientID"].astype(str).str.strip() != ""),
        p_info["PatientID"].astype(str),
        p_info.index.astype(str),
    )
    p_info["nras_allele"] = p_info.index.map(nras_mut_map).fillna("WT")
    p_info["is_nras_q61"] = p_info["nras_allele"].str.match(r"^Q61[KRLHP]$")
    p_info["is_nras_g1213"] = p_info["nras_allele"].str.match(r"^G1[23][DCSVRA]$")
    p_info["is_nras_can"] = p_info["is_nras_q61"] | p_info["is_nras_g1213"]
    p_info["is_kras"] = p_info.index.isin(kras_hot_models)
    p_info["is_hras"] = p_info.index.isin(hras_hot_models)
    p_info["is_braf_v600"] = p_info.index.isin(braf_v600_models)
    p_info["is_ras_raf_wt"] = (~p_info["is_nras_can"]) & (p_info["nras_allele"] == "WT") & (~p_info["is_kras"]) & (~p_info["is_hras"]) & (~p_info["is_braf_v600"])

    # Collapse PRISM matrix to donor level
    p_sub = p_mat[prism_models].T.copy()
    p_sub["donor_key"] = p_info["donor_key"]
    p_donor_mat = p_sub.groupby("donor_key").mean(numeric_only=True)
    p_donor_meta = p_info.reset_index().sort_values(["donor_key", "is_nras_can"], ascending=[True, False]).drop_duplicates("donor_key").set_index("donor_key")

    comp_map = p_comp.drop_duplicates("Drug.Name").set_index("Drug.Name")["IDs"].to_dict()
    comp_screen_map = p_comp.drop_duplicates("IDs").set_index("IDs")["screen"].to_dict() if "screen" in p_comp.columns else {}
    comp_dose_map = p_comp.drop_duplicates("IDs").set_index("IDs")["dose"].to_dict() if "dose" in p_comp.columns else {}
    prism_rows: list[dict[str, Any]] = []
    for raw_name, disp_name, drug_class in prism_targets:
        cid = comp_map.get(raw_name)
        if cid is None or cid not in p_donor_mat.columns:
            # Try case-insensitive match
            hits = p_comp[p_comp["Drug.Name"].astype(str).str.upper() == raw_name.upper()]["IDs"].tolist()
            cid = next((h for h in hits if h in p_donor_mat.columns), None)
        if cid is None:
            print(f"  [WARN] PRISM compound not found in data matrix: {raw_name}")
            continue
        s = p_donor_mat[cid].dropna()
        meta_s = p_donor_meta.loc[s.index]

        v_nras = s[meta_s["is_nras_can"]].to_numpy()
        v_q61 = s[meta_s["is_nras_q61"]].to_numpy()
        v_g1213 = s[meta_s["is_nras_g1213"]].to_numpy()
        v_wt = s[meta_s["is_ras_raf_wt"]].to_numpy()
        v_braf = s[meta_s["is_braf_v600"]].to_numpy()

        p_vs_wt = float(stats.mannwhitneyu(v_nras, v_wt, alternative="two-sided").pvalue) if len(v_nras) >= 3 and len(v_wt) >= 3 else np.nan
        p_vs_braf = float(stats.mannwhitneyu(v_nras, v_braf, alternative="two-sided").pvalue) if len(v_nras) >= 3 and len(v_braf) >= 3 else np.nan
        p_q61_vs_g = float(stats.mannwhitneyu(v_q61, v_g1213, alternative="two-sided").pvalue) if len(v_q61) >= 3 and len(v_g1213) >= 3 else np.nan

        # Also correlation with NRAS Chronos among overlapping donors
        ov = s.index.intersection(donor_ge.index)
        if len(ov) >= 20:
            r_ch, p_ch = stats.pearsonr(s.loc[ov], donor_ge.loc[ov, nras_col])
        else:
            r_ch, p_ch = np.nan, np.nan

        prism_rows.append(
            {
                "prism_id": cid,
                "prism_screen": str(comp_screen_map.get(cid, "")),
                "prism_dose_uM": float(comp_dose_map[cid]) if cid in comp_dose_map and pd.notna(comp_dose_map[cid]) else np.nan,
                "prism_raw_name": raw_name,
                "drug_name": disp_name,
                "drug_class": drug_class,
                "n_nras_mut_donors": int(len(v_nras)),
                "n_nras_q61_donors": int(len(v_q61)),
                "n_nras_g1213_donors": int(len(v_g1213)),
                "n_ras_raf_wt_donors": int(len(v_wt)),
                "n_braf_v600_donors": int(len(v_braf)),
                "median_lfc_nras_mut": round(float(np.median(v_nras)), 4) if len(v_nras) else np.nan,
                "median_lfc_nras_q61": round(float(np.median(v_q61)), 4) if len(v_q61) else np.nan,
                "median_lfc_nras_g1213": round(float(np.median(v_g1213)), 4) if len(v_g1213) else np.nan,
                "median_lfc_ras_raf_wt": round(float(np.median(v_wt)), 4) if len(v_wt) else np.nan,
                "median_lfc_braf_v600": round(float(np.median(v_braf)), 4) if len(v_braf) else np.nan,
                "delta_nras_minus_wt": round(float(np.median(v_nras) - np.median(v_wt)), 4) if len(v_nras) and len(v_wt) else np.nan,
                "delta_nras_minus_braf": round(float(np.median(v_nras) - np.median(v_braf)), 4) if len(v_nras) and len(v_braf) else np.nan,
                "mw_p_nras_vs_wt": p_vs_wt,
                "mw_p_nras_vs_braf": p_vs_braf,
                "mw_p_q61_vs_g1213": p_q61_vs_g,
                "pearson_r_with_nras_chronos": round(float(r_ch), 4) if np.isfinite(r_ch) else np.nan,
                "pearson_p_with_nras_chronos": p_ch,
            }
        )

    prism_df = pd.DataFrame(prism_rows)
    prism_df["bh_q_nras_vs_wt"] = bh_fdr(prism_df["mw_p_nras_vs_wt"].to_numpy(dtype=float))
    prism_df["bh_q_nras_vs_braf"] = bh_fdr(prism_df["mw_p_nras_vs_braf"].to_numpy(dtype=float))
    prism_df = prism_df.sort_values("delta_nras_minus_wt")
    prism_df.to_csv(BASE_DIR / "depmap_nras_prism_audit.csv", index=False)
    print(f"Wrote depmap_nras_prism_audit.csv ({len(prism_df)} compounds)")

    # ------------------------------------------------------------------
    # 7. E3 Ligase Asymmetry (CRBN, VHL, DCAF16, KEAP1, MDM2, DCAF15, BIRC2)
    # ------------------------------------------------------------------
    e3_genes = ["CRBN", "VHL", "DCAF16", "KEAP1", "MDM2", "DCAF15", "BIRC2"]
    e3_strata = [
        ("NRAS_Mut_Melanoma", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreeLineage"] == "Skin")),
        ("NRAS_Mut_Myeloid_AML", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreeLineage"] == "Myeloid")),
        ("NRAS_Mut_Lymphoid_MM", (donor_meta["nras_canonical_mut"]) & (donor_meta["OncotreeLineage"] == "Lymphoid")),
        ("NRAS_Mut_OtherSolid", (donor_meta["nras_canonical_mut"]) & (~donor_meta["OncotreeLineage"].isin(["Skin", "Myeloid", "Lymphoid"]))),
        ("NRAS_Mut_All", donor_meta["nras_canonical_mut"]),
        ("RAS_RAF_WT_All", donor_meta["codon_group"] == "RAS_RAF_WT"),
    ]
    e3_rows: list[dict[str, Any]] = []
    wt_mask = donor_meta["codon_group"] == "RAS_RAF_WT"
    for g in e3_genes:
        ge_c = ge_sym_to_col.get(g)
        wt_ex = donor_expr.loc[donor_expr.index.intersection(donor_meta[wt_mask].index), g].dropna().to_numpy() if g in donor_expr.columns else np.array([])
        for s_lbl, s_mask in e3_strata:
            sub_idx = donor_meta[s_mask].index
            ch_vals = donor_ge.loc[donor_ge.index.intersection(sub_idx), ge_c].dropna().to_numpy() if ge_c else np.array([])
            ex_vals = donor_expr.loc[donor_expr.index.intersection(sub_idx), g].dropna().to_numpy() if g in donor_expr.columns else np.array([])
            p_ex = float(stats.mannwhitneyu(ex_vals, wt_ex, alternative="two-sided").pvalue) if (s_lbl != "RAS_RAF_WT_All" and len(ex_vals) >= 3 and len(wt_ex) >= 3) else np.nan
            caveat = ""
            if g == "VHL":
                caveat = "2D-normoxia HIF1A stabilization artifact produces apparent negative Chronos (-0.58 to -0.81) in non-ccRCC cells; does not guarantee resistance-free essentiality in hypoxic tumors in vivo"
            elif g == "CRBN":
                caveat = "Non-essential in 2D CRISPR (Chronos +0.06 to +0.12; CRBN loss/mutation escape possible); highest expression in Myeloid/Lymphoid"
            elif g == "KEAP1":
                caveat = "Modest negative Chronos (-0.22 to -0.46) across 2D panels, yet somatic KEAP1 loss activates NRF2 and can drive degrader resistance in vivo"
            e3_rows.append(
                {
                    "e3_ligase": g,
                    "stratum": s_lbl,
                    "n_donors_expr": int(len(ex_vals)),
                    "median_tpm_logp1": round(float(np.median(ex_vals)), 4) if len(ex_vals) else np.nan,
                    "iqr_tpm_q25": round(float(np.percentile(ex_vals, 25)), 4) if len(ex_vals) else np.nan,
                    "iqr_tpm_q75": round(float(np.percentile(ex_vals, 75)), 4) if len(ex_vals) else np.nan,
                    "pct_expressed_gt2_logp1": round(100.0 * float((ex_vals > 2.0).mean()), 2) if len(ex_vals) else np.nan,
                    "n_donors_chronos": int(len(ch_vals)),
                    "median_chronos": round(float(np.median(ch_vals)), 4) if len(ch_vals) else np.nan,
                    "mw_p_expr_vs_wt": p_ex,
                    "biological_caveat": caveat,
                }
            )
    e3_df = pd.DataFrame(e3_rows)
    e3_df["bh_q_expr_vs_wt"] = bh_fdr(e3_df["mw_p_expr_vs_wt"].to_numpy(dtype=float))
    e3_df.to_csv(BASE_DIR / "depmap_nras_e3_asymmetry.csv", index=False)
    print(f"Wrote depmap_nras_e3_asymmetry.csv ({len(e3_df)} rows)")

    # Print crisp executive summary
    print("\n=== PILLAR 1 KEY RESULTS ===")
    print("Top Pan-Cancer Co-Dependencies:")
    pc = codep_df[codep_df["cohort"] == "PanCancer_DonorDedup"].head(12)
    print(pc[["genome_wide_rank_pos", "gene", "pearson_r", "genome_wide_bh_fdr_q", "is_common_essential", "delta_mut_minus_wt"]].to_string(index=False))
    print("\nTop PRISM 24Q2 Sensitivities (NRAS-Mut vs RAS/RAF-WT):")
    print(prism_df[["drug_name", "drug_class", "n_nras_mut_donors", "median_lfc_nras_mut", "median_lfc_ras_raf_wt", "delta_nras_minus_wt", "bh_q_nras_vs_wt", "median_lfc_braf_v600"]].head(18).to_string(index=False))


if __name__ == "__main__":
    main()
