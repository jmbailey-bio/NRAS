#!/usr/bin/env python3
"""Pillar 3: 27-Quarter Official FDA FAERS ASCII QDE Pharmacovigilance (2020Q1-2026Q3)
and Verbatim 2025-2026 NIH DailyMed SPL XML Audit for Oncogenic NRAS Melanoma &
MAPK-Pathway Therapies.

Exposure Architecture (Strict Zero-Leakage Melanoma Stratification):
  - Separates mutually exclusive MEK1/2 inhibitor monotherapy (binimetinib [MEKTOVI],
    trametinib [MEKINIST], cobimetinib [COTELLIC] with ZERO co-reported BRAF inhibitors)
    from BRAF+MEK dual regimens (encorafenib+binimetinib, dabrafenib+trametinib,
    vemurafenib+cobimetinib), pan-RAF tovorafenib (OJEMDA, global/oncology), and
    melanoma anti-PD-1 comparators (pembrolizumab, nivolumab with ZERO BRAF/MEK).
  - Also audits investigational NRAS/MAPK agents (naporafenib, belvarafenib, avutometinib,
    tunlametinib, daraxonrasib/RMC-6236) across all 27 quarters.

Methodological Rigor:
  - Streams all 27 official FDA FAERS ASCII QDE ZIPs (2020Q1-2026Q3).
  - Global case-level deduplication by latest (caseversion, fda_dt, primaryid).
  - Strict 27-quarter FDA DELET purge (60,429 deletions -> N = 9,779,939 surviving cases).
  - Excludes ROLE_COD == 'DN' (Drug Not Administered).
  - Adjudicates ALL indication terms per surviving (PRIMARYID, DRUG_SEQ) using a strict
    all-term pure-melanoma allowlist excluding anti-MDA5 dermatomyositis, competing
    primary malignancies, autoimmune/non-malignant terms, biomarkers, and procedures.
  - Computes 2x2 counts, ROR (95% CI), PRR, Noren IC/IC025, two-sided Fisher exact p,
    and within-family BH-FDR q, plus PS+SS sensitivity analyses and head-to-head contrasts,
    including disaggregated CPK lab elevation vs rhabdomyolysis, pure dermatitis acneiform
    vs 14-PT broad cutaneous rash, and May 2025-approved avutometinib (AVMAPKI).
  - Calendar-validated 4-state THER overlap DDI audit (strictly disclosing ther_start_avail_n,
    never claiming AE-onset timing) with Statin & Levothyroxine negative controls.
  - Downloads and parses verbatim 2025-2026 NIH DailyMed SPL XMLs for MEKTOVI, MEKINIST,
    COTELLIC, OJEMDA, AVMAPKI FAKZYNJA, BRAFTOVI, and TAFINLAR.

Zero hardcoded local paths; uses BASE_DIR / '.cache' for offline-replayable caching.
"""

from __future__ import annotations

import calendar
import json
import math
import os
import re
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from datetime import date
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("NRAS_CACHE_DIR", str(BASE_DIR / ".cache")))
FAERS_ZIP_DIR = CACHE_DIR / "faers_zips"
DAILYMED_DIR = CACHE_DIR / "dailymed"
FAERS_ZIP_DIR.mkdir(parents=True, exist_ok=True)
DAILYMED_DIR.mkdir(parents=True, exist_ok=True)

QUARTERS = [
    f"{yr}q{q}"
    for yr in range(2020, 2027)
    for q in range(1, 5)
    if not (yr == 2026 and q == 4)
]

FDA_QDE_URL_TMPL = "https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"

# Live-verified 2025-2026 NIH DailyMed SPL XML setIDs
DAILYMED_LABELS: dict[str, tuple[str, str, str]] = {
    "binimetinib": ("MEKTOVI", "6c3408ac-d401-4925-8a03-26591afbc240", "mektovi_6c3408ac.xml"),
    "trametinib": ("MEKINIST", "0002ad27-779d-42ab-83b5-bc65453412a1", "mekinist_0002ad27.xml"),
    "cobimetinib": ("COTELLIC", "c387579e-cee0-4334-bd1e-73f93ac1bde6", "cotellic_c387579e.xml"),
    "tovorafenib": ("OJEMDA", "ea3a9631-3a66-6a7c-e053-2995a90ae2ad", "ojemda_ea3a9631.xml"),
    "avutometinib": ("AVMAPKI FAKZYNJA", "65889527-1406-45df-8a85-e2690dcf427d", "avmapki_65889527.xml"),
    "encorafenib": ("BRAFTOVI", "235dfc38-0f0b-4037-b501-7a9f4294740c", "braftovi_235dfc38.xml"),
    "dabrafenib": ("TAFINLAR", "fee1e6b1-e1a5-4254-9f2e-a70e0f8dbdea", "tafinlar_fee1e6b1.xml"),
}

# Drug patterns (normalized uppercase)
TARGET_DRUG_PATTERNS: dict[str, re.Pattern[str]] = {
    "binimetinib": re.compile(r"\b(BINIMETINIB|MEKTOVI|MEK-?162|ARRY-?162)\b"),
    "trametinib": re.compile(r"\b(TRAMETINIB|MEKINIST|GSK-?1120212)\b"),
    "cobimetinib": re.compile(r"\b(COBIMETINIB|COTELLIC|GDC-?0973)\b"),
    "encorafenib": re.compile(r"\b(ENCORAFENIB|BRAFTOVI|LGX-?818)\b"),
    "dabrafenib": re.compile(r"\b(DABRAFENIB|TAFINLAR|GSK-?2118436)\b"),
    "vemurafenib": re.compile(r"\b(VEMURAFENIB|ZELBORAF|PLX-?4032)\b"),
    "tovorafenib": re.compile(r"\b(TOVORAFENIB|OJEMDA|DAY-?101|TAK-?580)\b"),
    "naporafenib": re.compile(r"\b(NAPORAFENIB|LXH-?254|ERAS-?254)\b"),
    "belvarafenib": re.compile(r"\b(BELVARAFENIB|HM-?95573|GDC-?5573)\b"),
    "avutometinib": re.compile(r"\b(AVUTOMETINIB|AVMAPKI|VS-?6766|RO-?5126766|CH-?5126766)\b"),
    "tunlametinib": re.compile(r"\b(TUNLAMETINIB|HL-?085)\b"),
    "daraxonrasib": re.compile(r"\b(DARAXONRASIB|RMC-?6236)\b"),
    "pembrolizumab": re.compile(r"\b(PEMBROLIZUMAB|KEYTRUDA)\b"),
    "nivolumab": re.compile(r"\b(NIVOLUMAB|OPDIVO)\b"),
}

CONCOMITANT_PATTERNS: dict[str, re.Pattern[str]] = {
    "systemic_corticosteroid": re.compile(
        r"\b(DEXAMETHASONE|PREDNISONE|PREDNISOLONE|METHYLPREDNISOLONE|HYDROCORTISONE)\b"
    ),
    "anticoagulant_antiplatelet": re.compile(
        r"\b(APIXABAN|ELIQUIS|RIVAROXABAN|XARELTO|ENOXAPARIN|LOVENOX|WARFARIN|COUMADIN|"
        r"DABIGATRAN|EDOXABAN|HEPARIN|CLOPIDOGREL|PLAVIX|ASPIRIN|ACETYLSALICYLIC)\b"
    ),
    "strong_cyp3a4_inhibitor": re.compile(
        r"\b(POSACONAZOLE|VORICONAZOLE|ITRACONAZOLE|KETOCONAZOLE|CLARITHROMYCIN|"
        r"RITONAVIR|COBICISTAT|NIRMATRELVIR|PAXLOVID|NEFAZODONE)\b"
    ),
    "cyp3a4_ugt_inducer": re.compile(
        r"\b(RIFAMPIN|RIFAMPICIN|CARBAMAZEPINE|PHENYTOIN|PHENOBARBITAL|ENZALUTAMIDE|ST\.?\s*JOHN)\b"
    ),
    "ppi_acid_reducer": re.compile(
        r"\b(OMEPRAZOLE|PRILOSEC|PANTOPRAZOLE|PROTONIX|ESOMEPRAZOLE|NEXIUM|"
        r"LANSOPRAZOLE|PREVACID|RABEPRAZOLE|DEXLANSOPRAZOLE|FAMOTIDINE|PEPCID)\b"
    ),
    "statin_negctrl": re.compile(
        r"\b(ATORVASTATIN|LIPITOR|ROSUVASTATIN|CRESTOR|SIMVASTATIN|ZOCOR|PRAVASTATIN)\b"
    ),
    "levothyroxine_negctrl": re.compile(
        r"\b(LEVOTHYROXINE|SYNTHROID|EUTHYROX|LEVOXYL)\b"
    ),
}

ANY_TARGET_RE = re.compile("|".join(f"(?:{p.pattern})" for p in TARGET_DRUG_PATTERNS.values()))
ANY_COMED_RE = re.compile("|".join(f"(?:{p.pattern})" for p in CONCOMITANT_PATTERNS.values()))

# Strict word-bounded melanoma indication allowlist & explicit exclusions (zero anti-MDA5 / non-melanoma leakage)
ANTI_MDA5_RE = re.compile(
    r"(ANTI-?MELANOMA|DIFFERENTIATION-ASSOCIATED\s+PROTEIN\s*5|ANTI-?MDA5|\bMDA5\b)"
)

INDI_EXCLUDE_RE = re.compile(
    r"(ANTI-?MELANOMA|DIFFERENTIATION-ASSOCIATED|ANTI-?MDA5|\bMDA5\b|\bANTIBODY\b|"
    r"\bDERMATOMYOSITIS\b|\bAUTOIMMUNE\b|\bMYOSITIS\b|\bINTERSTITIAL LUNG\b|"
    r"\bCANCER PAIN\b|\bTUMOUR PAIN\b|\bTUMOR PAIN\b|\bCANCER SURGERY\b|\bBENIGN\b|\bSCREENING\b|"
    r"\bPROPHYLAXIS\b|\bPREVENTIVE\b|\bVACCINATION\b|\bNAUSEA\b|\bVOMITING\b|\bANXIETY\b|\bDEPRESSION\b|"
    r"\bLYMPHATIC MAPPING\b|\bLYMPHODEPLETION\b|\bMELANOCYTIC NAEVUS\b|\bMELANOCYTIC NEVUS\b|"
    r"\bDYSPLASTIC NAEVUS\b|\bDYSPLASTIC NEVUS\b|\bGENE MUTATION\b|\bMUTATION POSITIVE\b|"
    r"\bGENE FUSION\b|\bGENE REARRANGEMENT\b|\bBIOMARKER\b|\bPRODUCT USED FOR UNKNOWN INDICATION\b|"
    r"\bOFF LABEL\b|\bUNAPPROVED INDICATION\b)"
)

# Strict melanoma malignancy allowlist (explicit clinical melanoma PTs; excludes bare substring match on anti-MDA5)
MELANOMA_INDI_RE = re.compile(
    r"^(?:MALIGNANT MELANOMA(?:\b.*)?|METASTATIC MALIGNANT MELANOMA(?:\b.*)?|"
    r"METASTATIC OCULAR MELANOMA(?:\b.*)?|MELANOMA METASTATIC(?:\b.*)?|"
    r"MELANOMA RECURRENT(?:\b.*)?|MELANOMA STAGE(?:\b.*)?|MELANOMA IN SITU(?:\b.*)?|"
    r"MELANOMA OF(?:\b.*)?|CUTANEOUS MELANOMA(?:\b.*)?|ACRAL LENTIGINOUS MELANOMA(?:\b.*)?|"
    r"NODULAR MELANOMA(?:\b.*)?|SUPERFICIAL SPREADING MELANOMA(?:\b.*)?|"
    r"MUCOSAL MELANOMA(?:\b.*)?|OCULAR MELANOMA(?:\b.*)?|UVEAL MELANOMA(?:\b.*)?|"
    r"CHOROID(?:AL)? MELANOMA(?:\b.*)?|CILIARY BODY MELANOMA(?:\b.*)?|"
    r"CONJUNCTIVAL MELANOMA(?:\b.*)?|INTRAOCULAR MELANOMA(?:\b.*)?|IRIS MELANOMA(?:\b.*)?|"
    r"RETINAL MELANOMA(?:\b.*)?|DESMOPLASTIC MELANOMA(?:\b.*)?|"
    r"CENTRAL NERVOUS SYSTEM MELANOMA(?:\b.*)?|GASTROINTESTINAL MELANOMA(?:\b.*)?|"
    r"GENITOURINARY MELANOMA(?:\b.*)?|LOCALI[SZ]ED MELANOMA(?:\b.*)?|"
    r"NA?EVOID MELANOMA(?:\b.*)?|OVARIAN MELANOMA(?:\b.*)?|"
    r"PRIMARY PULMONARY MELANOMA(?:\b.*)?|URETHRAL MELANOMA(?:\b.*)?|"
    r"AMELANOTIC MELANOMA(?:\b.*)?|LENTIGO MALIGNA MELANOMA(?:\b.*)?|"
    r"MELANOMA)$"
)

# Competing primary non-melanoma malignancies (used for diagnostic accounting alongside all-term allowlist purity)
COMPETING_NON_MELANOMA_RE = re.compile(
    r"\b(NON-SMALL CELL LUNG|SMALL CELL LUNG|LUNG CANCER|LUNG ADENOCARCINOMA|LUNG NEOPLASM|"
    r"COLORECTAL CANCER|COLON CANCER|RECTAL CANCER|ANORECTAL NEOPLASM|THYROID CANCER|ANAPLASTIC THYROID|"
    r"PAPILLARY THYROID|FOLLICULAR THYROID|BREAST CANCER|PROSTATE CANCER|PANCREATIC CANCER|"
    r"OVARIAN CANCER|GASTRIC CANCER|OESOPHAGEAL CANCER|ESOPHAGEAL CANCER|BLADDER CANCER|"
    r"ENDOMETRIAL CANCER|RENAL CELL|HEPATOCELLULAR|HEPATIC CANCER|CHOLANGIOCARCINOMA|HEAD AND NECK|"
    r"TONSIL CANCER|VULVAL CANCER|GLIOBLASTOMA|GLIOMA|ASTROCYTOMA|MEDULLOBLASTOMA|NEUROBLASTOMA|SARCOMA|"
    r"MESOTHELIOMA|HISTIOCYTOSIS|ERDHEIM-CHESTER|LANGERHANS|LEUK[AE]*MIA|LYMPHOMA|LYMPHOID NEOPLASM|"
    r"MYELOMA|MYELODYSPLASTIC|MYELOPROLIFERATIVE|CARCINOMA)\b"
)

AE_CLUSTERS: dict[str, set[str]] = {
    "Ocular_Retinopathy_Broad": {
        "RETINAL DETACHMENT", "SEROUS RETINOPATHY", "CHORIORETINOPATHY",
        "CENTRAL SEROUS CHORIORETINOPATHY", "RETINAL PIGMENT EPITHELIOPATHY",
        "DETACHMENT OF RETINAL PIGMENT EPITHELIUM", "MACULAR OEDEMA", "MACULAR EDEMA",
        "RETINAL OEDEMA", "RETINAL EDEMA", "RETINAL VEIN OCCLUSION", "RETINAL ARTERY OCCLUSION",
        "RETINOPATHY", "SUBRETINAL FLUID", "VISUAL IMPAIRMENT", "VISION BLURRED",
        "UVEITIS", "IRIDOCYCLITIS", "CHOROIDITIS", "VISUAL ACUITY REDUCED",
    },
    "Ocular_RPED_RVO_Strict": {
        "RETINAL DETACHMENT", "SEROUS RETINOPATHY", "CHORIORETINOPATHY",
        "CENTRAL SEROUS CHORIORETINOPATHY", "RETINAL PIGMENT EPITHELIOPATHY",
        "DETACHMENT OF RETINAL PIGMENT EPITHELIUM", "MACULAR OEDEMA", "MACULAR EDEMA",
        "RETINAL OEDEMA", "RETINAL EDEMA", "RETINAL VEIN OCCLUSION", "SUBRETINAL FLUID",
        "RETINOPATHY",
    },
    "Cardiomyopathy_LVEF_HF": {
        "EJECTION FRACTION DECREASED", "CARDIOMYOPATHY", "LEFT VENTRICULAR DYSFUNCTION",
        "CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "CARDIAC FAILURE ACUTE",
        "VENTRICULAR DYSFUNCTION", "CARDIOTOXICITY", "MYOCARDITIS",
    },
    "LVEF_Decreased_Strict": {
        "EJECTION FRACTION DECREASED", "CARDIOMYOPATHY", "LEFT VENTRICULAR DYSFUNCTION",
    },
    "CPK_Rhabdomyolysis_Myopathy": {
        "BLOOD CREATINE PHOSPHOKINASE INCREASED", "RHABDOMYOLYSIS", "MYOPATHY",
        "MYOSITIS", "MYALGIA", "CREATINE PHOSPHOKINASE INCREASED",
    },
    "CPK_Rhabdo_Strict": {
        "BLOOD CREATINE PHOSPHOKINASE INCREASED", "RHABDOMYOLYSIS",
    },
    "CPK_Lab_Increased_PT": {
        "BLOOD CREATINE PHOSPHOKINASE INCREASED", "CREATINE PHOSPHOKINASE INCREASED",
    },
    "Rhabdomyolysis_StrictPT": {
        "RHABDOMYOLYSIS",
    },
    "Broad_Cutaneous_Rash_14PT": {
        "DERMATITIS ACNEIFORM", "RASH", "RASH MACULO-PAPULAR", "RASH PAPULAR",
        "RASH ERYTHEMATOUS", "RASH PRURITIC", "RASH PUSTULAR", "ACNE",
        "PHOTOSENSITIVITY REACTION", "PALMAR-PLANTAR ERYTHRODYSAESTHESIA SYNDROME",
        "SKIN EXFOLIATION", "ERYTHEMA", "PRURITUS", "DRUG ERUPTION",
    },
    "Dermatitis_Acneiform_StrictPT": {
        "DERMATITIS ACNEIFORM", "ACNE",
    },
    "Photosensitivity_Strict": {
        "PHOTOSENSITIVITY REACTION", "SUNBURN", "PHOTODERMATOSIS",
    },
    "Diarrhea_Colitis_GI": {
        "DIARRHOEA", "DIARRHEA", "COLITIS", "ENTEROCOLITIS", "COLITIS ISCHAEMIC",
        "IMMUNE-MEDIATED ENTEROCOLITIS", "GASTROINTESTINAL PERFORATION",
        "INTESTINAL PERFORATION", "LARGE INTESTINE PERFORATION",
    },
    "VTE_Hemorrhage": {
        "PULMONARY EMBOLISM", "DEEP VEIN THROMBOSIS", "VENOUS THROMBOSIS",
        "VENOUS THROMBOSIS LIMB", "THROMBOSIS", "HAEMORRHAGE", "HEMORRHAGE",
        "CEREBRAL HAEMORRHAGE", "GASTROINTESTINAL HAEMORRHAGE", "EPISTAXIS",
        "SUBDURAL HAEMATOMA", "RECTAL HAEMORRHAGE", "HAEMATURIA",
    },
    "Hemorrhage_Strict": {
        "HAEMORRHAGE", "HEMORRHAGE", "CEREBRAL HAEMORRHAGE",
        "GASTROINTESTINAL HAEMORRHAGE", "EPISTAXIS", "SUBDURAL HAEMATOMA",
        "RECTAL HAEMORRHAGE", "HAEMATURIA", "HAEMOPTYSIS",
    },
    "Pyrexia_Febrile_Syndrome": {
        "PYREXIA", "HYPERPYREXIA", "CHILLS", "FEBRILE NEUTROPENIA",
        "INFLUENZA LIKE ILLNESS", "CYTOKINE RELEASE SYNDROME", "BODY TEMPERATURE INCREASED",
    },
    "Pyrexia_StrictPT": {
        "PYREXIA", "HYPERPYREXIA",
    },
    "Secondary_Cutaneous_Malignancy": {
        "SQUAMOUS CELL CARCINOMA OF SKIN", "KERATOACANTHOMA", "BASAL CELL CARCINOMA",
        "SKIN PAPILLOMA", "BOWEN'S DISEASE", "SQUAMOUS CELL CARCINOMA",
    },
    "Hepatotoxicity_DILI": {
        "DRUG-INDUCED LIVER INJURY", "HEPATOTOXICITY", "HEPATITIS", "HEPATIC FAILURE",
        "LIVER INJURY", "TRANSAMINASES INCREASED", "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED", "BLOOD BILIRUBIN INCREASED",
        "HYPERBILIRUBINAEMIA",
    },
}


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


@lru_cache(maxsize=65536)
def is_anti_mda5_term(pt: str) -> bool:
    u = str(pt).strip().upper()
    return ("MDA5" in u or "DIFFERENTIATION-ASSOCIATED" in u or "ANTI-MELANOMA" in u or "ANTIMELANOMA" in u) and bool(ANTI_MDA5_RE.search(u))


@lru_cache(maxsize=65536)
def is_pure_melanoma_indication(pt: str) -> bool:
    u = str(pt).strip().upper()
    if "MELANOMA" not in u:
        return False
    if ANTI_MDA5_RE.search(u) or INDI_EXCLUDE_RE.search(u) or COMPETING_NON_MELANOMA_RE.search(u):
        return False
    return bool(MELANOMA_INDI_RE.match(u))


def is_pure_melanoma_sequence(ipts: list[str]) -> bool:
    """Strict all-term per-(PRIMARYID, DRUG_SEQ) allowlist purity:
    Every recorded indication term on the qualifying drug sequence must independently
    satisfy the pure melanoma allowlist (zero anti-MDA5, zero competing cancers,
    zero autoimmune/non-malignant terms, zero biomarkers, zero procedures)."""
    cleaned = [str(t).strip() for t in ipts if str(t).strip()]
    return bool(cleaned) and all(is_pure_melanoma_indication(t) for t in cleaned)


def run_indication_unit_tests() -> None:
    pos = [
        "MALIGNANT MELANOMA",
        "METASTATIC MALIGNANT MELANOMA",
        "MELANOMA STAGE IV",
        "CUTANEOUS MELANOMA",
        "ACRAL LENTIGINOUS MELANOMA",
        "MELANOMA RECURRENT",
        "MUCOSAL MELANOMA",
        "UVEAL MELANOMA",
        "CHOROID MELANOMA",
        "DESMOPLASTIC MELANOMA",
        "NODULAR MELANOMA",
        "SUPERFICIAL SPREADING MELANOMA STAGE III",
    ]
    neg = [
        "ANTI-MELANOMA DIFFERENTIATION-ASSOCIATED PROTEIN 5 ANTIBODY POSITIVE",
        "ANTI-MDA5 ANTIBODY POSITIVE",
        "DERMATOMYOSITIS",
        "INTERSTITIAL LUNG DISEASE",
        "CANCER PAIN",
        "LYMPHATIC MAPPING",
        "MELANOCYTIC NAEVUS",
        "DYSPLASTIC NEVUS",
        "BRAF GENE MUTATION",
        "BRAF V600E MUTATION POSITIVE",
        "NRAS GENE MUTATION",
        "NON-SMALL CELL LUNG CANCER",
        "ANAPLASTIC THYROID CANCER",
        "MALIGNANT LYMPHOID NEOPLASM",
        "HEPATIC CANCER",
        "MALIGNANT ANORECTAL NEOPLASM",
        "LOW-GRADE GLIOMA",
        "ACUTE MYELOID LEUKAEMIA",
        "BENIGN SKIN LESION",
        "MELANOMA SCREENING",
        "PRODUCT USED FOR UNKNOWN INDICATION",
    ]
    for s in pos:
        assert is_pure_melanoma_indication(s), f"Failed positive melanoma test: {s}"
    for s in neg:
        assert not is_pure_melanoma_indication(s), f"Failed negative melanoma test: {s}"
    # Strict all-term sequence purity tests
    assert is_pure_melanoma_sequence(["MALIGNANT MELANOMA"])
    assert is_pure_melanoma_sequence(["METASTATIC MALIGNANT MELANOMA", "MALIGNANT MELANOMA STAGE IV"])
    impure_seqs = [
        ["ANTI-MELANOMA DIFFERENTIATION-ASSOCIATED PROTEIN 5 ANTIBODY POSITIVE"],
        ["MALIGNANT MELANOMA", "DERMATOMYOSITIS"],
        ["MALIGNANT MELANOMA", "MALIGNANT LYMPHOID NEOPLASM"],
        ["MALIGNANT MELANOMA", "HEPATIC CANCER"],
        ["MALIGNANT MELANOMA", "BRAF GENE MUTATION"],
        ["MALIGNANT MELANOMA", "LYMPHATIC MAPPING"],
        ["MALIGNANT MELANOMA", "CANCER PAIN"],
        ["MALIGNANT MELANOMA", "PRODUCT USED FOR UNKNOWN INDICATION"],
    ]
    for seq in impure_seqs:
        assert not is_pure_melanoma_sequence(seq), f"Failed impure sequence rejection: {seq}"
    print(
        f"Indication allowlist & all-term sequence purity unit tests PASSED "
        f"({len(pos)}/{len(pos)} pos, {len(neg)}/{len(neg)} neg, {len(impure_seqs)}/{len(impure_seqs)} impure sequences rejected)."
    )


def query_openfda_count_verify(endpoint: str, search_expr: str) -> int:
    """Portable OpenFDA query helper with strict NOT_FOUND->0 vs RuntimeError handling."""
    url = f"https://api.fda.gov/{endpoint}?search={urllib.parse.quote(search_expr)}&limit=1"
    req = urllib.request.Request(url, headers={"User-Agent": "NRAS-Translational-Study/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            payload = json.loads(resp.read().decode("utf-8"))
            return int(payload.get("meta", {}).get("results", {}).get("total", 0))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        if exc.code == 404 and "NOT_FOUND" in body and "ENDPOINT_NOT_FOUND" not in body:
            return 0
        raise RuntimeError(f"OpenFDA HTTP {exc.code} for {endpoint}: {body[:200]}") from exc


def find_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    pref_u = prefix.upper()
    for n in zf.namelist():
        bn = Path(n).name.upper()
        if bn.startswith(pref_u) and bn.endswith(".TXT"):
            return n
    return None


def ensure_qde_zips() -> list[Path]:
    paths: list[Path] = []
    for q in QUARTERS:
        p = FAERS_ZIP_DIR / f"faers_ascii_{q}.zip"
        if not p.exists():
            url = FDA_QDE_URL_TMPL.format(q=q)
            req = urllib.request.Request(url, headers={"User-Agent": "NRAS-Translational-Study/1.0"})
            with urllib.request.urlopen(req, timeout=180) as resp, open(p, "wb") as out:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)
        paths.append(p)
    return paths


def parse_age_years(val: str, unit: str) -> float | None:
    if not val:
        return None
    try:
        x = float(val)
    except ValueError:
        return None
    if x < 0:
        return None
    u = unit.upper()
    if u in ("YR", ""):
        y = x
    elif u == "MON":
        y = x / 12.0
    elif u == "WK":
        y = x / 52.1775
    elif u == "DY":
        y = x / 365.25
    elif u == "DEC":
        y = x * 10.0
    elif u == "HR":
        y = x / 8766.0
    else:
        return None
    return y if 0.0 <= y <= 120.0 else None


def parse_faers_date_strict(s: str) -> tuple[int, int, bool] | None:
    s = s.strip()
    if len(s) == 8 and s.isdigit():
        yy, mm, dd = int(s[:4]), int(s[4:6]), int(s[6:8])
        try:
            date(yy, mm, dd)
        except ValueError:
            return None
        d = int(s)
        return (d, d, True)
    if len(s) == 6 and s.isdigit():
        yy, mm = int(s[:4]), int(s[4:6])
        if 1 <= mm <= 12 and 1900 <= yy <= 2100:
            last_dd = calendar.monthrange(yy, mm)[1]
            return (int(s + "01"), int(f"{s}{last_dd:02d}"), False)
        return None
    if len(s) == 4 and s.isdigit():
        yy = int(s)
        if 1900 <= yy <= 2100:
            return (int(s + "0101"), int(s + "1231"), False)
    return None


def intervals_overlap(
    iv_a: list[tuple[tuple[int, int, bool] | None, tuple[int, int, bool] | None]],
    iv_b: list[tuple[tuple[int, int, bool] | None, tuple[int, int, bool] | None]],
) -> str:
    valid_a = [(s, e) for s, e in iv_a if s is not None or e is not None]
    valid_b = [(s, e) for s, e in iv_b if s is not None or e is not None]
    if not valid_a or not valid_b:
        return "dates_missing"

    def exact_bounded(s, e) -> tuple[int, int] | None:
        if s is not None and e is not None and s[2] and e[2] and s[0] <= e[0]:
            return (s[0], e[0])
        return None

    def exact_points(s, e) -> list[int]:
        pts = []
        if s is not None and s[2]:
            pts.append(s[0])
        if e is not None and e[2]:
            pts.append(e[0])
        if s is not None and e is not None and s[2] and e[2] and e[0] < s[0]:
            return []
        return pts

    for sa, ea in valid_a:
        ba = exact_bounded(sa, ea)
        pa = exact_points(sa, ea)
        for sb, eb in valid_b:
            bb = exact_bounded(sb, eb)
            pb = exact_points(sb, eb)
            if ba is not None and bb is not None and max(ba[0], bb[0]) <= min(ba[1], bb[1]):
                return "strict_overlap_confirmed"
            if ba is not None and any(ba[0] <= pt <= ba[1] for pt in pb):
                return "strict_overlap_confirmed"
            if bb is not None and any(bb[0] <= pt <= bb[1] for pt in pa):
                return "strict_overlap_confirmed"
            if pa and pb and (set(pa) & set(pb)):
                return "strict_overlap_confirmed"

    all_sep = True
    for sa, ea in valid_a:
        if sa is not None and ea is not None and ea[1] < sa[0]:
            all_sep = False
            break
        for sb, eb in valid_b:
            if sb is not None and eb is not None and eb[1] < sb[0]:
                all_sep = False
                break
            a_before_b = (ea is not None and sb is not None and ea[1] < sb[0])
            b_before_a = (eb is not None and sa is not None and eb[1] < sa[0])
            if not (a_before_b or b_before_a):
                all_sep = False
                break
        if not all_sep:
            break
    if all_sep:
        return "non_overlapping"

    return "indeterminate_partial_or_open"


def clean_round(val: float, ndigits: int = 3) -> float:
    if pd.isna(val):
        return np.nan
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def calc_disprop(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    N = a + b + c + d
    if a == 0 and c == 0:
        ror = ror_lo = ror_hi = np.nan
        corr = 0.0
    else:
        corr = 0.5 if min(a, b, c, d) == 0 else 0.0
        aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
        ror = (aa * dd) / (bb * cc) if (bb * cc) > 0 else np.nan
        se_ln = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd) if min(aa, bb, cc, dd) > 0 else np.nan
        ror_lo = math.exp(math.log(ror) - 1.96 * se_ln) if pd.notna(ror) and ror > 0 else np.nan
        ror_hi = math.exp(math.log(ror) + 1.96 * se_ln) if pd.notna(ror) and ror > 0 else np.nan

    p1 = (a / (a + b)) if (a + b) > 0 else 0.0
    p2 = (c / (c + d)) if (c + d) > 0 else 0.0
    prr = (p1 / p2) if p2 > 0 else np.nan

    E = ((a + b) * (a + c)) / N if N > 0 else 0.0
    ic = math.log2((a + 0.5) / (E + 0.5)) if (E + 0.5) > 0 else np.nan
    ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5) if pd.notna(ic) else np.nan

    _, p_fisher = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "a_drug_ae": int(a),
        "b_drug_noae": int(b),
        "c_comp_ae": int(c),
        "d_comp_noae": int(d),
        "Drug_AE_Pct": clean_round(100.0 * p1, 2),
        "Comp_AE_Pct": clean_round(100.0 * p2, 2),
        "ROR": clean_round(ror, 3),
        "ROR_CI95_Low": clean_round(ror_lo, 3),
        "ROR_CI95_High": clean_round(ror_hi, 3),
        "PRR": clean_round(prr, 3),
        "IC": clean_round(ic, 3),
        "IC025": clean_round(ic025, 3),
        "Fisher_p": float(p_fisher),
        "Haldane_Corrected": corr > 0,
    }


def parse_dailymed_labels() -> pd.DataFrame:
    ns = {"hl7": "urn:hl7-org:v3"}
    rows = []
    for drug_key, (brand, setid, fname) in DAILYMED_LABELS.items():
        xml_path = DAILYMED_DIR / fname
        if not xml_path.exists() or xml_path.stat().st_size < 1000:
            url = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml"
            req = urllib.request.Request(url, headers={"User-Agent": "NRAS-Translational-Study/1.0"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                xml_path.write_bytes(resp.read())

        root = ET.fromstring(xml_path.read_bytes())
        set_el = root.find("hl7:setId", ns)
        ver_el = root.find("hl7:versionNumber", ns)
        eff_el = root.find("hl7:effectiveTime", ns)
        set_id_val = set_el.attrib.get("root", "") if set_el is not None else ""
        ver_val = ver_el.attrib.get("value", "") if ver_el is not None else ""
        eff_val = eff_el.attrib.get("value", "") if eff_el is not None else ""
        assert set_id_val and ver_val, f"Missing setId/versionNumber in SPL XML for {brand}"

        sec_texts: dict[str, str] = {}
        sec5_subs: dict[str, str] = {}
        for sec in root.findall(".//hl7:section", ns):
            code_el = sec.find("hl7:code", ns)
            title_el = sec.find("hl7:title", ns)
            title = " ".join("".join(title_el.itertext()).split()) if title_el is not None else ""
            txt = " ".join("".join(sec.itertext()).split())
            if re.match(r"^5\.\d+\b", title):
                sec5_subs[title[:60]] = txt[:380]
            if code_el is None:
                continue
            code = code_el.attrib.get("code", "")
            if code in ("34066-1", "43685-7", "34073-7", "34067-9", "34068-7", "34084-4"):
                if code not in sec_texts or len(txt) > len(sec_texts[code]):
                    sec_texts[code] = txt

        wp = sec_texts.get("43685-7", "")
        ar = sec_texts.get("34084-4", "")
        ddi = sec_texts.get("34073-7", "")
        ind = sec_texts.get("34067-9", "")
        up_wp = wp.upper()
        up_ar = ar.upper()

        # Extract targeted Section 5 snippets for verbatim audit
        def find_sub(kw: str) -> str:
            for t, s in sec5_subs.items():
                if kw in t.upper():
                    return s
            return ""

        cpk_ar_excerpt = ""
        m_cpk = re.search(r"(.{0,80}(?:creatine phosphokinase|CPK).{0,160})", ar, flags=re.I)
        if m_cpk:
            cpk_ar_excerpt = m_cpk.group(1).strip()

        rows.append(
            {
                "Drug": drug_key,
                "Brand_Name": brand,
                "DailyMed_SetID": set_id_val,
                "SPL_Version": ver_val,
                "Effective_Time": eff_val,
                "Has_Boxed_Warning": bool(sec_texts.get("34066-1", "")),
                "Sec5_Cardiomyopathy_Warning": ("CARDIOMYOPATHY" in up_wp or "LEFT VENTRICULAR" in up_wp),
                "Sec5_Ocular_RPED_RVO_Warning": ("OCULAR" in up_wp or "RETINOPATHY" in up_wp or "RETINAL" in up_wp),
                "Sec5_Rhabdo_CPK_Warning": ("RHABDOMYOLYSIS" in up_wp or "CPK" in up_wp or "CREATINE PHOSPHOKINASE" in up_wp),
                "Sec6_1_CPK_Lab_Mention": ("CREATINE PHOSPHOKINASE" in up_ar or "CPK" in up_ar),
                "Sec5_VTE_Warning": ("VENOUS THROMBOEMBOLI" in up_wp),
                "Sec5_Hemorrhage_Warning": ("HEMORRHAGE" in up_wp),
                "Sec5_Pyrexia_Warning": ("FEBRILE" in up_wp or "PYREXIA" in up_wp),
                "Sec5_Photosensitivity_Warning": ("PHOTOSENSITIVITY" in up_wp),
                "Sec5_Dermatologic_Warning": ("DERMATOLOGIC" in up_wp or "SKIN TOXICITY" in up_wp or "RASH" in up_wp or "SKIN REACTION" in up_wp),
                "Sec5_Growth_Effect_Pediatric": ("EFFECT ON GROWTH" in up_wp or "EFFECTS ON GROWTH" in up_wp or "GROWTH VELOCITY" in up_wp),
                "Sec5_Ocular_Excerpt": (find_sub("OCULAR") or find_sub("RETIN") or find_sub("OPHTHALM"))[:360],
                "Sec5_Cardio_Excerpt": (find_sub("CARDIOMYOPATHY") or find_sub("CARDIAC"))[:360],
                "Sec5_CPK_Rhabdo_Excerpt": (find_sub("RHABDO") or find_sub("CPK"))[:360],
                "Sec6_1_CPK_Excerpt": cpk_ar_excerpt[:300],
                "Sec5_Other_Key_Excerpt": (find_sub("FEBRILE") or find_sub("PHOTO") or find_sub("HEMORRHAGE") or find_sub("DERMATOLOGIC") or find_sub("SKIN"))[:360],
                "Sec7_DDI_Excerpt": ddi[:420],
                "Indications_Excerpt": ind[:320],
            }
        )
    ldf = pd.DataFrame(rows)
    ldf.to_csv(BASE_DIR / "faers_nras_label_audit.csv", index=False)
    print(f"Wrote faers_nras_label_audit.csv ({len(ldf)} live 2025-2026 DailyMed SPL XMLs parsed)")
    return ldf


def main() -> None:
    run_indication_unit_tests()
    parse_dailymed_labels()

    # Live OpenFDA API cross-check (verifying NOT_FOUND->0 vs real error handling)
    openfda_check = {}
    for d in ["binimetinib", "trametinib", "cobimetinib", "tovorafenib"]:
        try:
            openfda_check[d] = query_openfda_count_verify(
                "drug/event.json",
                f'patient.drug.medicinalproduct:"{d.upper()}"',
            )
        except Exception as exc:
            openfda_check[d] = f"ERR:{exc}"
    print(f"Live OpenFDA cross-check totals: {openfda_check}")

    zips = ensure_qde_zips()
    print(f"=== Pillar 3: Scanning {len(zips)} Official FDA FAERS ASCII QDE ZIPs ({QUARTERS[0]}..{QUARTERS[-1]}) ===")

    # ------------------------------------------------------------------
    # PASS 1: Global caseid deduplication + 27-quarter FDA DELET purge
    # ------------------------------------------------------------------
    deleted_cases: set[str] = set()
    latest_case: dict[str, tuple[int, int, int, int, int, float | None, str, str]] = {}

    for qi, zp in enumerate(zips):
        with zipfile.ZipFile(zp) as zf:
            for n in zf.namelist():
                if "DELET" in n.upper() and n.lower().endswith(".txt"):
                    with zf.open(n) as fh:
                        for raw in fh:
                            cid = raw.decode("utf-8", errors="replace").strip()
                            if cid and cid.isdigit():
                                deleted_cases.add(cid)

            demo_m = find_member(zf, "DEMO")
            assert demo_m is not None, f"Missing DEMO in {zp}"
            with zf.open(demo_m) as fh:
                hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                idx_pid = hdr.index("primaryid")
                idx_cid = hdr.index("caseid")
                idx_ver = hdr.index("caseversion")
                idx_fdt = hdr.index("fda_dt")
                idx_age = hdr.index("age") if "age" in hdr else -1
                idx_acod = hdr.index("age_cod") if "age_cod" in hdr else -1
                idx_sex = hdr.index("sex") if "sex" in hdr else -1
                idx_ctry = hdr.index("occr_country") if "occr_country" in hdr else (hdr.index("reporter_country") if "reporter_country" in hdr else -1)
                q_yr = int(QUARTERS[qi][:4])

                for raw in fh:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= max(idx_pid, idx_cid, idx_ver, idx_fdt):
                        continue
                    cid = parts[idx_cid].strip()
                    pid_s = parts[idx_pid].strip()
                    if not cid or not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    ver = int(parts[idx_ver]) if parts[idx_ver].isdigit() else 0
                    fdt_s = parts[idx_fdt].strip()
                    fdt = int(fdt_s) if fdt_s.isdigit() else 0
                    fyr = int(fdt_s[:4]) if len(fdt_s) >= 4 and fdt_s[:4].isdigit() else q_yr

                    prev = latest_case.get(cid)
                    if prev is None or (ver, fdt, pid) > (prev[0], prev[1], prev[2]):
                        age_yr = parse_age_years(
                            parts[idx_age].strip() if idx_age >= 0 and idx_age < len(parts) else "",
                            parts[idx_acod].strip() if idx_acod >= 0 and idx_acod < len(parts) else "",
                        )
                        sex = parts[idx_sex].strip().upper() if idx_sex >= 0 and idx_sex < len(parts) else ""
                        ctry = parts[idx_ctry].strip().upper() if idx_ctry >= 0 and idx_ctry < len(parts) else ""
                        latest_case[cid] = (ver, fdt, pid, qi, fyr, age_yr, sex, ctry)

    n_before_del = len(latest_case)
    for cid in deleted_cases:
        latest_case.pop(cid, None)
    n_deleted_applied = n_before_del - len(latest_case)

    active_by_q: dict[int, set[int]] = defaultdict(set)
    pid_meta: dict[int, tuple[int, int, float | None, str, str]] = {}
    for _, (_, _, pid, qi, fyr, age_yr, sex, ctry) in latest_case.items():
        active_by_q[qi].add(pid)
        pid_meta[pid] = (qi, fyr, age_yr, sex, ctry)
    total_global_cases = len(pid_meta)
    del latest_case

    print(
        f"Pass 1 complete: {n_before_del:,} pre-deletion DEMO cases - {n_deleted_applied:,} FDA-deleted "
        f"= {total_global_cases:,} canonical unique surviving cases."
    )

    # ------------------------------------------------------------------
    # PASS 2: Stream DRUG, INDI (zero-leakage melanoma), REAC, OUTC, THER
    # ------------------------------------------------------------------
    global_ae_counts: Counter[str] = Counter()
    mel_ps_pids: set[int] = set()
    mel_ps_ae_counts: Counter[str] = Counter()
    mel_ps_ss_pids: set[int] = set()
    mel_ps_ss_ae_counts: Counter[str] = Counter()

    drug_ps_pids: dict[str, set[int]] = defaultdict(set)
    drug_ps_ss_pids: dict[str, set[int]] = defaultdict(set)
    drug_any_pids: dict[str, set[int]] = defaultdict(set)
    drug_ps_mel_pids: dict[str, set[int]] = defaultdict(set)
    drug_ps_ss_mel_pids: dict[str, set[int]] = defaultdict(set)

    # Per-case maps strictly for target-drug cases
    target_case_aes: dict[int, set[str]] = defaultdict(set)
    target_case_outcomes: dict[int, set[str]] = defaultdict(set)
    target_case_comeds: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    target_case_drug_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    target_case_ther: dict[int, dict[str, list[tuple[tuple[int, int, bool] | None, tuple[int, int, bool] | None]]]] = defaultdict(lambda: defaultdict(list))
    target_case_indis: dict[int, set[str]] = defaultdict(set)

    n_mda5_excluded_seqs = 0
    n_competing_malignancy_excluded = 0
    n_impure_coterm_seqs_excluded = 0
    qualifying_mel_terms_audit: set[str] = set()

    pt_to_clusters: dict[str, list[str]] = defaultdict(list)
    for cname, ptset in AE_CLUSTERS.items():
        for pt in ptset:
            pt_to_clusters[pt].append(cname)

    for qi, zp in enumerate(zips):
        act_pids = active_by_q.get(qi)
        if not act_pids:
            continue

        with zipfile.ZipFile(zp) as zf:
            q_ps_seqs: dict[int, set[str]] = defaultdict(set)
            q_ps_ss_seqs: dict[int, set[str]] = defaultdict(set)
            q_target_pids: set[int] = set()
            q_target_ps_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
            q_target_ps_ss_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
            q_comed_hits: dict[int, list[tuple[str, str]]] = defaultdict(list)

            drug_m = find_member(zf, "DRUG")
            assert drug_m is not None
            with zf.open(drug_m) as fh:
                hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                idx_pid = hdr.index("primaryid")
                idx_dseq = hdr.index("drug_seq")
                idx_role = hdr.index("role_cod")
                idx_dname = hdr.index("drugname")
                idx_prod = hdr.index("prod_ai") if "prod_ai" in hdr else -1

                for raw in fh:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= max(idx_pid, idx_dseq, idx_role, idx_dname):
                        continue
                    pid_s = parts[idx_pid].strip()
                    if not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    if pid not in act_pids:
                        continue
                    role = parts[idx_role].strip().upper()
                    if role == "DN":
                        continue
                    dseq = parts[idx_dseq].strip()
                    if role == "PS":
                        q_ps_seqs[pid].add(dseq)
                    if role in ("PS", "SS"):
                        q_ps_ss_seqs[pid].add(dseq)

                    dn = parts[idx_dname].strip().upper()
                    pa = parts[idx_prod].strip().upper() if idx_prod >= 0 and idx_prod < len(parts) else ""
                    combined = f"{dn} {pa}" if pa else dn

                    if ANY_TARGET_RE.search(combined):
                        for dkey, pat in TARGET_DRUG_PATTERNS.items():
                            if pat.search(combined):
                                q_target_pids.add(pid)
                                drug_any_pids[dkey].add(pid)
                                target_case_drug_seqs[pid][dkey].add(dseq)
                                if role == "PS":
                                    drug_ps_pids[dkey].add(pid)
                                    q_target_ps_seqs[pid][dkey].add(dseq)
                                if role in ("PS", "SS"):
                                    drug_ps_ss_pids[dkey].add(pid)
                                    q_target_ps_ss_seqs[pid][dkey].add(dseq)

                    if ANY_COMED_RE.search(combined):
                        q_comed_hits[pid].append((dseq, combined))

            for pid in q_target_pids:
                for dseq, combined in q_comed_hits.get(pid, []):
                    for ckey, cpat in CONCOMITANT_PATTERNS.items():
                        if cpat.search(combined):
                            target_case_comeds[pid][ckey].add(dseq)
            del q_comed_hits

            # 2. INDI: adjudicate ALL indication terms per (pid, iseq)
            q_mel_ps_pids: set[int] = set()
            q_mel_ps_ss_pids: set[int] = set()
            indi_m = find_member(zf, "INDI")
            if indi_m is not None:
                seq_indis: dict[tuple[int, str], list[str]] = defaultdict(list)
                with zf.open(indi_m) as fh:
                    hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    idx_pid = hdr.index("primaryid")
                    idx_iseq = hdr.index("indi_drug_seq")
                    idx_pt = hdr.index("indi_pt")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(idx_pid, idx_iseq, idx_pt):
                            continue
                        pid_s = parts[idx_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in act_pids:
                            continue
                        iseq = parts[idx_iseq].strip()
                        ipt = parts[idx_pt].strip()
                        if ipt:
                            seq_indis[(pid, iseq)].append(ipt)

                for (pid, iseq), ipts in seq_indis.items():
                    if pid in q_target_pids:
                        for dkey, seqs in q_target_ps_ss_seqs.get(pid, {}).items():
                            if iseq in seqs:
                                target_case_indis[pid].update(t.upper() for t in ipts)

                    if any(is_anti_mda5_term(t) for t in ipts):
                        if iseq in q_ps_ss_seqs.get(pid, ()):
                            n_mda5_excluded_seqs += 1
                        continue
                    has_mel = any(is_pure_melanoma_indication(t) for t in ipts)
                    if not has_mel:
                        continue
                    # Enforce STRICT all-term per-(PRIMARYID, DRUG_SEQ) allowlist purity!
                    if not is_pure_melanoma_sequence(ipts):
                        if iseq in q_ps_ss_seqs.get(pid, ()):
                            n_impure_coterm_seqs_excluded += 1
                            if any(bool(COMPETING_NON_MELANOMA_RE.search(t.upper())) and not is_pure_melanoma_indication(t) for t in ipts):
                                n_competing_malignancy_excluded += 1
                        continue

                    if iseq in q_ps_seqs.get(pid, ()):
                        q_mel_ps_pids.add(pid)
                        qualifying_mel_terms_audit.update(t.upper() for t in ipts)
                    if iseq in q_ps_ss_seqs.get(pid, ()):
                        q_mel_ps_ss_pids.add(pid)
                        qualifying_mel_terms_audit.update(t.upper() for t in ipts)

                    if pid in q_target_pids:
                        for dkey, seqs in q_target_ps_seqs.get(pid, {}).items():
                            if iseq in seqs:
                                drug_ps_mel_pids[dkey].add(pid)
                        for dkey, seqs in q_target_ps_ss_seqs.get(pid, {}).items():
                            if iseq in seqs:
                                drug_ps_ss_mel_pids[dkey].add(pid)

            mel_ps_pids.update(q_mel_ps_pids)
            mel_ps_ss_pids.update(q_mel_ps_ss_pids)

            # 3. REAC
            reac_m = find_member(zf, "REAC")
            assert reac_m is not None
            q_pid_clusters: dict[int, set[str]] = defaultdict(set)
            with zf.open(reac_m) as fh:
                hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                idx_pid = hdr.index("primaryid")
                idx_pt = hdr.index("pt")
                for raw in fh:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= max(idx_pid, idx_pt):
                        continue
                    pid_s = parts[idx_pid].strip()
                    if not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    if pid not in act_pids:
                        continue
                    pt = parts[idx_pt].strip().upper()
                    cls_list = pt_to_clusters.get(pt)
                    if cls_list:
                        q_pid_clusters[pid].update(cls_list)

            for pid, cset in q_pid_clusters.items():
                in_mps = pid in q_mel_ps_pids
                in_mpss = pid in q_mel_ps_ss_pids
                in_tg = pid in q_target_pids
                for c in cset:
                    global_ae_counts[c] += 1
                    if in_mps:
                        mel_ps_ae_counts[c] += 1
                    if in_mpss:
                        mel_ps_ss_ae_counts[c] += 1
                if in_tg:
                    target_case_aes[pid].update(cset)

            # 4. OUTC (target cases only)
            outc_m = find_member(zf, "OUTC")
            if outc_m is not None:
                with zf.open(outc_m) as fh:
                    hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    idx_pid = hdr.index("primaryid")
                    idx_oc = hdr.index("outc_cod")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(idx_pid, idx_oc):
                            continue
                        pid_s = parts[idx_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid in q_target_pids:
                            target_case_outcomes[pid].add(parts[idx_oc].strip().upper())

            # 5. THER (target cases only)
            ther_m = find_member(zf, "THER")
            if ther_m is not None:
                with zf.open(ther_m) as fh:
                    hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    idx_pid = hdr.index("primaryid")
                    idx_dseq = hdr.index("dsg_drug_seq")
                    idx_sdt = hdr.index("start_dt")
                    idx_edt = hdr.index("end_dt")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(idx_pid, idx_dseq, idx_sdt, idx_edt):
                            continue
                        pid_s = parts[idx_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in q_target_pids:
                            continue
                        dseq = parts[idx_dseq].strip()
                        sdt = parse_faers_date_strict(parts[idx_sdt])
                        edt = parse_faers_date_strict(parts[idx_edt])
                        target_case_ther[pid][dseq].append((sdt, edt))

    # Post-scan zero-contamination runtime assertion on all qualifying melanoma indication terms
    impure_survivors = [t for t in qualifying_mel_terms_audit if not is_pure_melanoma_indication(t)]
    assert not impure_survivors, f"CONTAMINATION DETECTED in qualifying melanoma terms: {impure_survivors[:10]}"
    assert not any(ANTI_MDA5_RE.search(t) for t in qualifying_mel_terms_audit), "Anti-MDA5 contamination detected!"
    print(
        f"Pass 2 complete: Melanoma PS N={len(mel_ps_pids):,} | Melanoma PS+SS N={len(mel_ps_ss_pids):,} "
        f"| Anti-MDA5 seqs excluded={n_mda5_excluded_seqs:,} | Impure co-term seqs excluded={n_impure_coterm_seqs_excluded:,} "
        f"(competing malignancies={n_competing_malignancy_excluded:,}) | Zero contamination verified ({len(qualifying_mel_terms_audit)} unique pure melanoma PTs)."
    )

    # ------------------------------------------------------------------
    # Build Strict Mutually Exclusive Regimen Strata (Zero BRAF/MEK Cross-Contamination)
    # ------------------------------------------------------------------
    braf_any_all = drug_any_pids["encorafenib"] | drug_any_pids["dabrafenib"] | drug_any_pids["vemurafenib"]
    mek_any_all = drug_any_pids["binimetinib"] | drug_any_pids["trametinib"] | drug_any_pids["cobimetinib"]
    mapk_any_all = braf_any_all | mek_any_all

    # Primary Melanoma PS+SS universe is essential for dual BRAF+MEK regimens (since in dual therapy
    # one drug is often coded PS and the partner SS!), while MEK monotherapy strictly excludes ANY BRAF inhibitor!
    # We also audit strict PS-only sensitivity cleanly!
    mel_strata: dict[str, set[int]] = {
        "binimetinib_mono_mel": drug_ps_ss_mel_pids["binimetinib"] - braf_any_all,
        "trametinib_mono_mel": drug_ps_ss_mel_pids["trametinib"] - braf_any_all,
        "cobimetinib_mono_mel": drug_ps_ss_mel_pids["cobimetinib"] - braf_any_all,
        "encorafenib_binimetinib_mel": (drug_ps_ss_mel_pids["binimetinib"] | drug_ps_ss_mel_pids["encorafenib"]) & drug_any_pids["binimetinib"] & drug_any_pids["encorafenib"],
        "dabrafenib_trametinib_mel": (drug_ps_ss_mel_pids["trametinib"] | drug_ps_ss_mel_pids["dabrafenib"]) & drug_any_pids["trametinib"] & drug_any_pids["dabrafenib"],
        "vemurafenib_cobimetinib_mel": (drug_ps_ss_mel_pids["cobimetinib"] | drug_ps_ss_mel_pids["vemurafenib"]) & drug_any_pids["cobimetinib"] & drug_any_pids["vemurafenib"],
        "pembrolizumab_mel": drug_ps_ss_mel_pids["pembrolizumab"] - mapk_any_all,
        "nivolumab_mel": drug_ps_ss_mel_pids["nivolumab"] - mapk_any_all,
    }
    mel_strata["mek_mono_pooled_mel"] = (
        mel_strata["binimetinib_mono_mel"]
        | mel_strata["trametinib_mono_mel"]
        | mel_strata["cobimetinib_mono_mel"]
    )
    # Strict PS-only sensitivity cohorts within mel_ps_pids
    mel_ps_only_strata: dict[str, set[int]] = {
        "binimetinib_mono_mel_PS": drug_ps_mel_pids["binimetinib"] - braf_any_all,
        "trametinib_mono_mel_PS": drug_ps_mel_pids["trametinib"] - braf_any_all,
        "cobimetinib_mono_mel_PS": drug_ps_mel_pids["cobimetinib"] - braf_any_all,
    }
    # Global (All-FAERS) strata for MEK mono, pan-RAF tovorafenib, RAF/MEK clamp avutometinib, and investigational NRAS agents
    global_strata: dict[str, set[int]] = {
        "binimetinib_mono_global": drug_ps_ss_pids["binimetinib"] - braf_any_all,
        "trametinib_mono_global": drug_ps_ss_pids["trametinib"] - braf_any_all,
        "cobimetinib_mono_global": drug_ps_ss_pids["cobimetinib"] - braf_any_all,
        "tovorafenib_global": drug_ps_ss_pids["tovorafenib"],
        "avutometinib_global": drug_ps_ss_pids["avutometinib"],
        "naporafenib_global": drug_any_pids["naporafenib"],
        "belvarafenib_global": drug_any_pids["belvarafenib"],
        "tunlametinib_global": drug_any_pids["tunlametinib"],
        "daraxonrasib_global": drug_any_pids["daraxonrasib"],
    }

    # 1. Demographics, outcomes & top recorded indications table
    demo_rows: list[dict[str, Any]] = []
    all_cohort_map = {**mel_strata, **mel_ps_only_strata, **global_strata}
    for cname, pids in all_cohort_map.items():
        n = len(pids)
        ages = [pid_meta[p][2] for p in pids if pid_meta[p][2] is not None]
        sexes = Counter(pid_meta[p][3] for p in pids)
        ctrys = Counter(pid_meta[p][4] for p in pids if pid_meta[p][4])
        ind_cnt = Counter(t for p in pids for t in target_case_indis.get(p, ()))
        n_de = sum(1 for p in pids if "DE" in target_case_outcomes[p])
        n_ho = sum(1 for p in pids if "HO" in target_case_outcomes[p])
        n_lt = sum(1 for p in pids if "LT" in target_case_outcomes[p])
        top_ctry = ";".join(f"{k}:{v}" for k, v in ctrys.most_common(3))
        top_indi = ";".join(f"{k}:{v}" for k, v in ind_cnt.most_common(3))
        demo_rows.append(
            {
                "cohort": cname,
                "universe": "Melanoma_PS_SS" if cname in mel_strata else ("Melanoma_PS_Only" if cname in mel_ps_only_strata else "Global_FAERS"),
                "n_cases": n,
                "n_age_avail": len(ages),
                "median_age_yr": round(float(np.median(ages)), 1) if ages else np.nan,
                "iqr_age_q25": round(float(np.percentile(ages, 25)), 1) if ages else np.nan,
                "iqr_age_q75": round(float(np.percentile(ages, 75)), 1) if ages else np.nan,
                "pct_female": round(100.0 * sexes["F"] / max(1, sexes["F"] + sexes["M"]), 1) if (sexes["F"] + sexes["M"]) > 0 else np.nan,
                "n_death_DE": n_de,
                "pct_death_DE": round(100.0 * n_de / max(1, n), 2) if n else np.nan,
                "n_hosp_HO": n_ho,
                "pct_hosp_HO": round(100.0 * n_ho / max(1, n), 2) if n else np.nan,
                "n_lifethreat_LT": n_lt,
                "top_countries": top_ctry,
                "top_indications": top_indi,
            }
        )
    demo_df = pd.DataFrame(demo_rows)
    demo_df.to_csv(BASE_DIR / "faers_nras_cohort_demographics.csv", index=False)
    print(f"Wrote faers_nras_cohort_demographics.csv ({len(demo_df)} cohorts)")

    # 2. Temporal trends (2020-2026Q3) for primary melanoma strata + tovorafenib + avutometinib
    temp_rows: list[dict[str, Any]] = []
    for cname in [
        "binimetinib_mono_mel", "trametinib_mono_mel", "cobimetinib_mono_mel",
        "encorafenib_binimetinib_mel", "dabrafenib_trametinib_mel", "vemurafenib_cobimetinib_mel",
        "tovorafenib_global", "avutometinib_global",
    ]:
        pids = all_cohort_map[cname]
        yr_cnt = Counter(pid_meta[p][1] for p in pids)
        for yr in range(2020, 2027):
            temp_rows.append({"cohort": cname, "year": yr, "n_cases": int(yr_cnt.get(yr, 0))})
    pd.DataFrame(temp_rows).to_csv(BASE_DIR / "faers_nras_temporal_trends.csv", index=False)
    print("Wrote faers_nras_temporal_trends.csv")

    # 3. Disproportionality: Melanoma PS+SS cohorts vs rest-of-Melanoma background,
    #    Melanoma PS-only sensitivity, and Global Tovorafenib / MEK mono vs Global FAERS
    disprop_rows: list[dict[str, Any]] = []
    n_mel_pss = len(mel_ps_ss_pids)
    n_mel_ps = len(mel_ps_pids)

    for cname in [
        "binimetinib_mono_mel", "trametinib_mono_mel", "cobimetinib_mono_mel", "mek_mono_pooled_mel",
        "encorafenib_binimetinib_mel", "dabrafenib_trametinib_mel", "vemurafenib_cobimetinib_mel",
        "pembrolizumab_mel", "nivolumab_mel",
    ]:
        pids = mel_strata[cname]
        n_d = len(pids)
        for ae in AE_CLUSTERS:
            a = sum(1 for p in pids if ae in target_case_aes[p])
            b = n_d - a
            c = mel_ps_ss_ae_counts[ae] - a
            d = (n_mel_pss - n_d) - c
            row = {"stratum": "Melanoma_PS_SS", "drug_cohort": cname, "comparator": "Rest_of_Melanoma_PS_SS", "ae_cluster": ae, "n_drug": n_d, "n_universe": n_mel_pss}
            row.update(calc_disprop(a, b, c, d))
            disprop_rows.append(row)

    # Strict PS-only Melanoma sensitivity
    for cname in ["binimetinib_mono_mel_PS", "trametinib_mono_mel_PS", "cobimetinib_mono_mel_PS"]:
        pids = mel_ps_only_strata[cname]
        n_d = len(pids)
        for ae in [
            "Ocular_RPED_RVO_Strict", "LVEF_Decreased_Strict", "CPK_Rhabdo_Strict",
            "CPK_Lab_Increased_PT", "Rhabdomyolysis_StrictPT",
            "Broad_Cutaneous_Rash_14PT", "Dermatitis_Acneiform_StrictPT",
            "Pyrexia_StrictPT", "Hemorrhage_Strict",
        ]:
            a = sum(1 for p in pids if ae in target_case_aes[p])
            b = n_d - a
            c = mel_ps_ae_counts[ae] - a
            d = (n_mel_ps - n_d) - c
            row = {"stratum": "Melanoma_PS_Only_Sens", "drug_cohort": cname, "comparator": "Rest_of_Melanoma_PS", "ae_cluster": ae, "n_drug": n_d, "n_universe": n_mel_ps}
            row.update(calc_disprop(a, b, c, d))
            disprop_rows.append(row)

    # Global FAERS audit (pan-RAF tovorafenib OJEMDA, RAF/MEK clamp avutometinib AVMAPKI, and global MEK mono)
    for cname in ["tovorafenib_global", "avutometinib_global", "binimetinib_mono_global", "trametinib_mono_global", "cobimetinib_mono_global"]:
        pids = global_strata[cname]
        n_d = len(pids)
        for ae in AE_CLUSTERS:
            a = sum(1 for p in pids if ae in target_case_aes[p])
            b = n_d - a
            c = global_ae_counts[ae] - a
            d = (total_global_cases - n_d) - c
            row = {"stratum": "Global_FAERS", "drug_cohort": cname, "comparator": "Rest_of_Global_FAERS", "ae_cluster": ae, "n_drug": n_d, "n_universe": total_global_cases}
            row.update(calc_disprop(a, b, c, d))
            disprop_rows.append(row)

    disprop_df = pd.DataFrame(disprop_rows)
    disprop_df["BH_FDR_q"] = np.nan
    for st, grp in disprop_df.groupby("stratum"):
        disprop_df.loc[grp.index, "BH_FDR_q"] = bh_fdr(grp["Fisher_p"].to_numpy(dtype=float))
    disprop_df.to_csv(BASE_DIR / "faers_nras_disproportionality.csv", index=False)
    print(f"Wrote faers_nras_disproportionality.csv ({len(disprop_df)} rows)")

    # 4. Head-to-Head Regimen Contrasts (strictly disjoint case sets!)
    global_mek_pool = global_strata["binimetinib_mono_global"] | global_strata["trametinib_mono_global"] | global_strata["cobimetinib_mono_global"]
    h2h_specs = [
        ("binimetinib_mono_vs_enco_bini", mel_strata["binimetinib_mono_mel"], mel_strata["encorafenib_binimetinib_mel"], "Binimetinib mono vs Encorafenib+Binimetinib (Melanoma)"),
        ("trametinib_mono_vs_dabra_tram", mel_strata["trametinib_mono_mel"], mel_strata["dabrafenib_trametinib_mel"], "Trametinib mono vs Dabrafenib+Trametinib (Melanoma)"),
        ("cobimetinib_mono_vs_vemu_cobi", mel_strata["cobimetinib_mono_mel"], mel_strata["vemurafenib_cobimetinib_mel"], "Cobimetinib mono vs Vemurafenib+Cobimetinib (Melanoma)"),
        ("binimetinib_mono_vs_trametinib_mono", mel_strata["binimetinib_mono_mel"], mel_strata["trametinib_mono_mel"], "Binimetinib mono vs Trametinib mono (Melanoma)"),
        ("enco_bini_vs_dabra_tram", mel_strata["encorafenib_binimetinib_mel"], mel_strata["dabrafenib_trametinib_mel"], "Encorafenib+Binimetinib vs Dabrafenib+Trametinib (Melanoma)"),
        ("mek_mono_vs_pembrolizumab", mel_strata["mek_mono_pooled_mel"], mel_strata["pembrolizumab_mel"], "MEK mono pooled vs Pembrolizumab (Melanoma)"),
        ("tovorafenib_vs_mek_mono_global", global_strata["tovorafenib_global"], global_mek_pool, "Tovorafenib (pan-RAF, pediatric LGG) vs MEK mono pooled (Global)"),
        ("avutometinib_vs_mek_mono_global", global_strata["avutometinib_global"], global_mek_pool, "Avutometinib (RAF/MEK clamp, predominantly LGSOC) vs MEK mono pooled (Global)"),
    ]
    h2h_rows: list[dict[str, Any]] = []
    for hid, set_a, set_b, label in h2h_specs:
        # Guarantee strictly disjoint comparison sets
        sa = set_a - set_b
        sb = set_b - set_a
        na, nb = len(sa), len(sb)
        for ae in AE_CLUSTERS:
            a = sum(1 for p in sa if ae in target_case_aes[p])
            b = na - a
            c = sum(1 for p in sb if ae in target_case_aes[p])
            d = nb - c
            row = {"contrast_id": hid, "contrast_label": label, "ae_cluster": ae, "n_arm_A": na, "n_arm_B": nb}
            row.update(calc_disprop(a, b, c, d))
            h2h_rows.append(row)
    h2h_df = pd.DataFrame(h2h_rows)
    h2h_df["BH_FDR_q"] = bh_fdr(h2h_df["Fisher_p"].to_numpy(dtype=float))
    h2h_df.to_csv(BASE_DIR / "faers_nras_head_to_head.csv", index=False)
    print(f"Wrote faers_nras_head_to_head.csv ({len(h2h_df)} rows)")

    # 5. Calendar-Validated 4-State THER Overlap DDI Audit (with Statin & Levothyroxine negative controls)
    # Audit within Melanoma MEK monotherapy pooled + individual MEK regimens (all melanoma cases exposed to each MEK inhibitor)
    ddi_cohorts = {
        "MEK_Mono_Melanoma": (mel_strata["mek_mono_pooled_mel"], ["binimetinib", "trametinib", "cobimetinib"]),
        "Binimetinib_All_Melanoma": (drug_ps_ss_mel_pids["binimetinib"], ["binimetinib"]),
        "Trametinib_All_Melanoma": (drug_ps_ss_mel_pids["trametinib"], ["trametinib"]),
        "Cobimetinib_All_Melanoma": (drug_ps_ss_mel_pids["cobimetinib"], ["cobimetinib"]),
    }
    ddi_pairs = [
        ("systemic_corticosteroid", "Hemorrhage_Strict"),
        ("systemic_corticosteroid", "Diarrhea_Colitis_GI"),
        ("systemic_corticosteroid", "VTE_Hemorrhage"),
        ("anticoagulant_antiplatelet", "Hemorrhage_Strict"),
        ("strong_cyp3a4_inhibitor", "Ocular_RPED_RVO_Strict"),
        ("strong_cyp3a4_inhibitor", "CPK_Rhabdo_Strict"),
        ("strong_cyp3a4_inhibitor", "Cardiomyopathy_LVEF_HF"),
        ("cyp3a4_ugt_inducer", "Ocular_RPED_RVO_Strict"),
        ("ppi_acid_reducer", "Diarrhea_Colitis_GI"),
        ("statin_negctrl", "CPK_Rhabdo_Strict"),
        ("statin_negctrl", "Ocular_RPED_RVO_Strict"),
        ("levothyroxine_negctrl", "Ocular_RPED_RVO_Strict"),
        ("levothyroxine_negctrl", "Cardiomyopathy_LVEF_HF"),
        ("levothyroxine_negctrl", "CPK_Rhabdo_Strict"),
        ("levothyroxine_negctrl", "Hemorrhage_Strict"),
    ]

    ddi_rows: list[dict[str, Any]] = []
    for dcoh, (pids, dkeys) in ddi_cohorts.items():
        n_tot = len(pids)
        for comed, ae in ddi_pairs:
            exposed = {p for p in pids if target_case_comeds[p].get(comed)}
            unexposed = pids - exposed
            a = sum(1 for p in exposed if ae in target_case_aes[p])
            b = len(exposed) - a
            c = sum(1 for p in unexposed if ae in target_case_aes[p])
            d = len(unexposed) - c

            # 4-state calendar-validated THER overlap among exposed cases (NEVER fabricating AE-onset timing!)
            st_cnt = Counter()
            ther_start_avail_n = 0
            for p in exposed:
                iv_drug = []
                for dk in dkeys:
                    for sq in target_case_drug_seqs[p].get(dk, ()):
                        iv_drug.extend(target_case_ther[p].get(sq, []))
                iv_cm = []
                for sq in target_case_comeds[p].get(comed, ()):
                    iv_cm.extend(target_case_ther[p].get(sq, []))
                if any(s is not None for s, _ in iv_drug) and any(s is not None for s, _ in iv_cm):
                    ther_start_avail_n += 1
                st_cnt[intervals_overlap(iv_drug, iv_cm)] += 1

            # Confirmed-overlap sensitivity (strict_overlap_confirmed vs unexposed)
            conf_pids = set()
            for p in exposed:
                iv_drug = [iv for dk in dkeys for sq in target_case_drug_seqs[p].get(dk, ()) for iv in target_case_ther[p].get(sq, [])]
                iv_cm = [iv for sq in target_case_comeds[p].get(comed, ()) for iv in target_case_ther[p].get(sq, [])]
                if intervals_overlap(iv_drug, iv_cm) == "strict_overlap_confirmed":
                    conf_pids.add(p)
            a_conf = sum(1 for p in conf_pids if ae in target_case_aes[p])
            b_conf = len(conf_pids) - a_conf
            conf_stat = calc_disprop(a_conf, b_conf, c, d) if len(conf_pids) > 0 else {"ROR": np.nan, "Fisher_p": np.nan}

            row = {
                "cohort": dcoh,
                "n_cohort": n_tot,
                "comedication": comed,
                "ae_cluster": ae,
                "n_exposed": len(exposed),
                "ther_start_avail_n": ther_start_avail_n,
                "ther_strict_overlap_n": int(st_cnt["strict_overlap_confirmed"]),
                "ther_non_overlap_n": int(st_cnt["non_overlapping"]),
                "ther_indeterminate_n": int(st_cnt["indeterminate_partial_or_open"]),
                "ther_dates_missing_n": int(st_cnt["dates_missing"]),
                "confirmed_overlap_a_ae": a_conf,
                "confirmed_overlap_ROR": conf_stat["ROR"],
                "confirmed_overlap_p": conf_stat["Fisher_p"],
            }
            row.update(calc_disprop(a, b, c, d))
            ddi_rows.append(row)

    ddi_df = pd.DataFrame(ddi_rows)
    ddi_df["BH_FDR_q"] = np.nan
    for dcoh, grp in ddi_df.groupby("cohort"):
        ddi_df.loc[grp.index, "BH_FDR_q"] = bh_fdr(grp["Fisher_p"].to_numpy(dtype=float))
    ddi_df.to_csv(BASE_DIR / "faers_nras_ddi_summary.csv", index=False)
    print(f"Wrote faers_nras_ddi_summary.csv ({len(ddi_df)} DDI rows)")

    # Save audit metadata to .cache/
    tov_pids = global_strata["tovorafenib_global"]
    tov_cpk_only = [p for p in tov_pids if "CPK_Lab_Increased_PT" in target_case_aes[p] and "Rhabdomyolysis_StrictPT" not in target_case_aes[p]]
    tov_rhabdo = [p for p in tov_pids if "Rhabdomyolysis_StrictPT" in target_case_aes[p]]
    meta_out = {
        "quarters": f"{QUARTERS[0]}-{QUARTERS[-1]}",
        "n_quarters": len(QUARTERS),
        "n_pre_deletion_cases": n_before_del,
        "n_deleted_cases_purged": n_deleted_applied,
        "n_surviving_global_cases": total_global_cases,
        "n_melanoma_ps_cases": n_mel_ps,
        "n_melanoma_ps_ss_cases": n_mel_pss,
        "n_mda5_seqs_excluded": n_mda5_excluded_seqs,
        "n_impure_coterm_seqs_excluded": n_impure_coterm_seqs_excluded,
        "n_competing_malignancy_seqs_excluded": n_competing_malignancy_excluded,
        "n_unique_pure_melanoma_pts": len(qualifying_mel_terms_audit),
        "tovorafenib_cpk_only_n": len(tov_cpk_only),
        "tovorafenib_cpk_only_hosp_n": sum(1 for p in tov_cpk_only if "HO" in target_case_outcomes[p]),
        "tovorafenib_rhabdo_n": len(tov_rhabdo),
        "tovorafenib_rhabdo_hosp_n": sum(1 for p in tov_rhabdo if "HO" in target_case_outcomes[p]),
        "openfda_cross_check": openfda_check,
    }
    (CACHE_DIR / "faers_nras_audit_meta.json").write_text(json.dumps(meta_out, indent=2), encoding="utf-8")

    print("\n=== PILLAR 3 COHORT COUNTS ===")
    print(demo_df[["cohort", "universe", "n_cases", "median_age_yr", "pct_death_DE", "pct_hosp_HO", "top_indications"]].to_string(index=False))
    print(f"\nTovorafenib CPK disaggregation: CPK-only={len(tov_cpk_only)} (HO={meta_out['tovorafenib_cpk_only_hosp_n']}), Rhabdomyolysis={len(tov_rhabdo)} (HO={meta_out['tovorafenib_rhabdo_hosp_n']})")


if __name__ == "__main__":
    main()
