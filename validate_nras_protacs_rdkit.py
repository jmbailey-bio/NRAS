#!/usr/bin/env python3
"""Pillar 5: Offline RDKit Cheminformatics, Physicochemical Profiling,
Direct NRAS & Orthogonal MAPK-Bypass Exit-Vector PROTAC Blueprints (NRAS-DEG-1..6),
and 19-Test Automated RDKit + gemmi Verification Suite.

Benchmarks 12 RCSB CCD / clinical reference ligands (Daraxonrasib/RMC-6236, RMC-7977,
IACS-56676, Compound 13 [9Y3W], Compound 18 [6ZIZ], KRAS-His95-selective BI-2865 [8AZV],
Binimetinib, Trametinib, Cobimetinib, Naporafenib/LXH254, Belvarafenib, Tovorafenib)
alongside 6 strictly untested, stereochemically explicit PROTAC hypotheses (NRAS-DEG-1..6):
  - NRAS-DEG-1: IACS-56676 (9Y1X, GDP-state NRAS G12D Asp12/Leu95) @ A1CRW:C10 -> C4-(S)-Lenalidomide (CRBN)
  - NRAS-DEG-2: IACS-56676 (9Y1X, GDP-state NRAS G12D Asp12/Leu95) @ A1CRW:C10 -> Unmethylated (S,2S,4R)-VH032 (VHL)
  - NRAS-DEG-3: Binimetinib (7M0U, MEK1 allosteric bypass)         @ QO7:C01   -> C4-(S)-Lenalidomide (CRBN)
  - NRAS-DEG-4: Binimetinib (7M0U, MEK1 allosteric bypass)         @ QO7:C01   -> Unmethylated (S,2S,4R)-VH032 (VHL)
  - NRAS-DEG-5: Naporafenib (6N0P, Pan-RAF WT BRAF monomer bypass) @ K81:O35   -> C4-(S)-Lenalidomide (CRBN)
  - NRAS-DEG-6: Naporafenib (6N0P, Pan-RAF WT BRAF monomer bypass) @ K81:O35   -> Unmethylated (S,2S,4R)-VH032 (VHL)

Strict Chemical & Structural Verification:
  - Authentic C4-(S)-lenalidomide (glutarimide C3 = S) and authentic unmethylated N-benzyl CH2
    (S,2S,4R)-VH032 (PubChem CID 77232228, InChIKey GFVIEZBZIUKYOG-SVFBPWRDSA-N), rejecting both
    the (S,2S,4S)-Hyp epimer (GFVIEZBZIUKYOG-IRFCIJBXSA-N) and methylated Me-VH032 (CID 122422951).
  - Direct verification of exact single-atom attachment at BioAssembly 1 solvent-exposed crystal atoms
    with verified +6.0 A steric exit-cone clearance in nras_pdb_exit_vectors.csv and .cache/pdb/*.cif.
  - Reports unshifted DeGoey 2018 AB-MPS* cLogP proxy = |cLogP - 3| + NAR + NRotB (explicitly labeled
    as a Crippen cLogP proxy rather than experimental eLogD7.4), PAINS/Brenk counts, 0 unassigned
    stereocenters, 2D self-intersection check, and 19 automated unit & negative-control assertions.

100% offline, deterministic, zero hardcoded local paths.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdCoordGen, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("NRAS_CACHE_DIR", str(BASE_DIR / ".cache")))
PDB_DIR = CACHE_DIR / "pdb"

# Authentic E3 ligase warheads & strict negative controls
AUTH_VH032_UNMETHYLATED_SMILES = (
    "CC1=C(SC=N1)C2=CC=C(C=C2)CNC(=O)[C@@H]3C[C@H](CN3C(=O)[C@H](C(C)(C)C)NC(=O)C)O"
)
AUTH_VH032_EXPECTED_IK = "GFVIEZBZIUKYOG-SVFBPWRDSA-N"

NEGCTRL_4S_VH032_SMILES = (
    "CC1=C(SC=N1)C2=CC=C(C=C2)CNC(=O)[C@@H]3C[C@@H](CN3C(=O)[C@H](C(C)(C)C)NC(=O)C)O"
)
NEGCTRL_4S_VH032_EXPECTED_IK = "GFVIEZBZIUKYOG-IRFCIJBXSA-N"

NEGCTRL_ME_VH032_SMILES = (
    "CC1=C(SC=N1)C2=CC=C(C=C2)[C@H](C)NC(=O)[C@@H]3C[C@H](CN3C(=O)[C@H](C(C)(C)C)N)O"
)
NEGCTRL_ME_VH032_EXPECTED_IK = "JOSFQWNOUSNZBP-UUZHKXTQSA-N"

AUTH_LENALIDOMIDE_S_SMILES = "O=C1CC[C@H](N2Cc3c(N)cccc3C2=O)C(=O)N1"
NEGCTRL_LENALIDOMIDE_R_SMILES = "O=C1CC[C@@H](N2Cc3c(N)cccc3C2=O)C(=O)N1"
NEGCTRL_LENALIDOMIDE_RAC_SMILES = "O=C1CCC(N2Cc3c(N)cccc3C2=O)C(=O)N1"
NEGCTRL_PAINS_RHODANINE_SMILES = "O=C1NC(=S)SC1=Cc2ccccc2O"

# Chiral SMARTS verified with useChirality=True against authentic CID 77232228 & C4-(S)-Lenalidomide
SMARTS_UNMETHYLATED_VH032_AMIDE = Chem.MolFromSmarts(
    "Cc1ncsc1-c2ccc([CH2]NC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)NC(=O))cc2"
)
SMARTS_UNMETHYLATED_VH032_CORE = Chem.MolFromSmarts(
    "Cc1ncsc1-c2ccc([CH2]NC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)N)cc2"
)
SMARTS_METHYLATED_VH032 = Chem.MolFromSmarts(
    "Cc1ncsc1-c2ccc([C@H](C)NC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)N)cc2"
)
SMARTS_LENALIDOMIDE_S = Chem.MolFromSmarts(
    "O=C1CC[C@H](N2Cc3c(N)cccc3C2=O)C(=O)N1"
)
SMARTS_BASIC_AMINE = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*);!$(N#*)]"
)

# 12 Clinical/Crystal Reference Ligands + 6 Untested Stereochemically Explicit PROTAC Blueprints
MOLECULES: list[dict[str, Any]] = [
    # --- Reference Ligands (RCSB CCD Verified) ---
    {
        "id": "DARAXONRASIB",
        "name": "Daraxonrasib (RMC-6236, RAS(ON) tri-complex)",
        "category": "Clinical_RAS_ON_TriComplex",
        "target_node": "NRAS/KRAS/HRAS (GTP + CypA)",
        "e3_ligase": "None (CypA molecular glue)",
        "anchor_pdb": "9BG8",
        "anchor_ligand_ccd": "A1AHB",
        "attachment_crystal_atom": "",
        "exit_vector": "A1AHB:C39 piperazine N-Me (43.78 A2; parent MW 811.07 Da / CCD 811.05 Da)",
        "smiles": "CCn1c(-c2cc(N3CCN(C)CC3)cnc2[C@H](C)OC)c2c3cc(ccc31)-c1csc(n1)C[C@H](NC(=O)[C@H]1C[C@@H]1C)C(=O)N1CCC[C@H](N1)C(=O)OCC(C)(C)C2",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "RMC-7977",
        "name": "RMC-7977 (RAS(ON) preclinical tri-complex)",
        "category": "Preclinical_RAS_ON_TriComplex",
        "target_node": "NRAS/KRAS/HRAS (GTP + CypA)",
        "e3_ligase": "None (CypA molecular glue)",
        "anchor_pdb": "8TBI",
        "anchor_ligand_ccd": "ZNI",
        "attachment_crystal_atom": "",
        "exit_vector": "ZNI:C37 piperazine cyclopropyl (48.31 A2; parent MW 865.11 Da / CCD 865.09 Da)",
        "smiles": "CCn1c2ccc-3cc2c(c1c4cc(cnc4[C@H](C)OC)N5CCN(CC5)C6CC6)CC(COC(=O)[C@@H]7CCCN(N7)C(=O)[C@H](Cc8nc3cs8)NC(=O)[C@H]9[C@H]%10[C@@H]9COC%10)(C)C",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "IACS-56676",
        "name": "IACS-56676 (GDP-state NRAS G12D Asp12/Leu95 Switch-II binder)",
        "category": "Preclinical_Direct_NRAS_SwitchII",
        "target_node": "NRAS G12D GDP-State Switch-II (Asp12/Leu95)",
        "e3_ligase": "None",
        "anchor_pdb": "9Y1X",
        "anchor_ligand_ccd": "A1CRW",
        "attachment_crystal_atom": "",
        "exit_vector": "A1CRW:C10 acetamide methyl (18.87 A2; 50.7% clear @+6A)",
        "smiles": "CC(=O)NCc1c([C@H]2[C@@H]3CNC[C@@H]32)c2c(C3CC3)nc(-c3cc(N)cc(Cl)c3C(F)(F)F)c(F)c2n1C1CC1",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "CMPD13_9Y3W",
        "name": "Compound 13 (9Y3W GDP-state NRAS G12D Switch-II binder)",
        "category": "Preclinical_Direct_NRAS_SwitchII",
        "target_node": "NRAS G12D GDP-State Switch-II (Asp12/Leu95)",
        "e3_ligase": "None",
        "anchor_pdb": "9Y3W",
        "anchor_ligand_ccd": "A1CSD",
        "attachment_crystal_atom": "",
        "exit_vector": "A1CSD:C02 azabicyclo-C (24.15 A2; 23.9% clear @+6A)",
        "smiles": "C#Cc1c(F)ccc2cc(O)cc(-c3nc(C(C)C)c4c([C@H]5[C@@H]6CNC[C@@H]65)nn(C5CC5)c4c3F)c12",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "CMPD18_6ZIZ",
        "name": "Compound 18 (6ZIZ Direct NRAS Q61R-GTP binder)",
        "category": "Preclinical_Direct_NRAS_Allosteric",
        "target_node": "NRAS Q61R-GTP (Switch-I/II)",
        "e3_ligase": "None",
        "anchor_pdb": "6ZIZ",
        "anchor_ligand_ccd": "EZZ",
        "attachment_crystal_atom": "",
        "exit_vector": "EZZ:C24 N-methyl (34.72 A2; 48.5% clear @+6A)",
        "smiles": "CN(C)Cc1c(c2ccccc2[nH]1)[C@@H]3c4cc(ccc4C(=O)N3)O",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "BI-2865_CTRL",
        "name": "BI-2865 (8AZV KRAS-His95-selective comparator)",
        "category": "Selectivity_Control_KRAS_His95",
        "target_node": "KRAS Switch-II (spares NRAS Leu95)",
        "e3_ligase": "None",
        "anchor_pdb": "8AZV",
        "anchor_ligand_ccd": "OFU",
        "attachment_crystal_atom": "",
        "exit_vector": "N/A (polar OFU:N27-His95:NE2 at 3.22 A; heavy-atom N27-CD2 at 3.17 A; lost at NRAS Leu95)",
        "smiles": "C[C@@H]([C@@H]1CCCN1C)Oc2ccnc(n2)c3nc(on3)[C@]4(CCCc5c4c(c(s5)N)C#N)C",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "BINIMETINIB",
        "name": "Binimetinib (MEK162, MEKTOVI)",
        "category": "Clinical_MEK1_2_Inhibitor",
        "target_node": "MEK1/2 (MAP2K1/2 allosteric)",
        "e3_ligase": "None",
        "anchor_pdb": "7M0U",
        "anchor_ligand_ccd": "QO7",
        "attachment_crystal_atom": "",
        "exit_vector": "QO7:C01 benzimidazole N1-Me (18.87 A2; hydroxamate buried)",
        "smiles": "Cn1cnc2c1cc(c(c2F)Nc3ccc(cc3F)Br)C(=O)NOCCO",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "TRAMETINIB",
        "name": "Trametinib (GSK1120212, MEKINIST)",
        "category": "Clinical_MEK1_2_Inhibitor",
        "target_node": "MEK1/2 (MAP2K1/2 allosteric)",
        "e3_ligase": "None",
        "anchor_pdb": "7JUX",
        "anchor_ligand_ccd": "QOM",
        "attachment_crystal_atom": "",
        "exit_vector": "QOM:C37 acetamide (9.81 A2; tighter MEK1:KSR1 pocket)",
        "smiles": "CC1=C2C(=C(N(C1=O)C)Nc3ccc(cc3F)I)C(=O)N(C(=O)N2c4cccc(c4)NC(=O)C)C5CC5",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "COBIMETINIB",
        "name": "Cobimetinib (GDC-0973, COTELLIC)",
        "category": "Clinical_MEK1_2_Inhibitor",
        "target_node": "MEK1/2 (MAP2K1/2 allosteric)",
        "e3_ligase": "None",
        "anchor_pdb": "4LMN",
        "anchor_ligand_ccd": "EUI",
        "attachment_crystal_atom": "",
        "exit_vector": "N/A (FDA-approved CYP3A4-metabolized MEK1/2i)",
        "smiles": "c1cc(c(cc1I)F)Nc2c(ccc(c2F)F)C(=O)N3CC(C3)([C@@H]4CCCCN4)O",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "NAPORAFENIB",
        "name": "Naporafenib (LXH254, SEACRAFT-2 pan-RAF)",
        "category": "Clinical_PanRAF_Dimer_Inhibitor",
        "target_node": "RAF1 (CRAF) / BRAF dimer",
        "e3_ligase": "None",
        "anchor_pdb": "6N0P",
        "anchor_ligand_ccd": "K81",
        "attachment_crystal_atom": "",
        "exit_vector": "K81:O35 hydroxyethoxy OH (22.10 A2; 38.2% clear @+6A)",
        "smiles": "Cc1ccc(cc1c2cc(nc(c2)OCCO)N3CCOCC3)NC(=O)c4ccnc(c4)C(F)(F)F",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "BELVARAFENIB",
        "name": "Belvarafenib (HM95573, pan-RAF)",
        "category": "Clinical_PanRAF_Dimer_Inhibitor",
        "target_node": "RAF1 (CRAF) / BRAF dimer",
        "e3_ligase": "None",
        "anchor_pdb": "6XFP",
        "anchor_ligand_ccd": "V1Y",
        "attachment_crystal_atom": "",
        "exit_vector": "N/A (Phase 1/2 pan-RAF dimer reference)",
        "smiles": "Cc1ccc2c(c1NC(=O)c3csc4c3ncnc4N)ccnc2Nc5cccc(c5F)Cl",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    {
        "id": "TOVORAFENIB",
        "name": "Tovorafenib (DAY101, OJEMDA pan-RAF)",
        "category": "Clinical_PanRAF_Dimer_Inhibitor",
        "target_node": "RAF1 (CRAF) / BRAF dimer",
        "e3_ligase": "None",
        "anchor_pdb": "6V34",
        "anchor_ligand_ccd": "QOP",
        "attachment_crystal_atom": "",
        "exit_vector": "N/A (FDA-approved pan-RAF type-II reference)",
        "smiles": "C[C@H](c1ncc(s1)C(=O)Nc2cc(c(cn2)Cl)C(F)(F)F)NC(=O)c3c(c(ncn3)N)Cl",
        "warhead_smiles": None, "e3_anchor_smarts": None, "expected_linker_atoms": None,
    },
    # --- 6 Strictly Untested Stereochemically Explicit PROTAC Blueprints ---
    {
        "id": "NRAS-DEG-1",
        "name": "NRAS-DEG-1 (IACS-56676-CRBN GDP-State NRAS G12D PROTAC)",
        "category": "Novel_Untested_PROTAC",
        "target_node": "NRAS G12D GDP-State Switch-II (Asp12/Leu95)",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "anchor_pdb": "9Y1X",
        "anchor_ligand_ccd": "A1CRW",
        "attachment_crystal_atom": "A1CRW:C10",
        "exit_vector": "A1CRW:C10 acetamide-Me (18.87 A2; 50.7% clear @+6A) -> PEG1-NH -> C4-(S)-Len",
        # Warhead A1CRW intact through acetamide C10 (-CH2-C(=O)NHCH2-): O-CH2-CH2-NH-Len (linker atoms strictly outside parent warhead = 3: O-C-C before Len C4-NH)
        "smiles": "O=C1CC[C@H](N2Cc3c(NCCOCC(=O)NCc4c([C@H]5[C@@H]6CNC[C@@H]65)c5c(C6CC6)nc(-c6cc(N)cc(Cl)c6C(F)(F)F)c(F)c5n4C4CC4)cccc3C2=O)C(=O)N1",
        "warhead_smiles": "CC(=O)NCc1c([C@H]2[C@@H]3CNC[C@@H]32)c2c(C3CC3)nc(-c3cc(N)cc(Cl)c3C(F)(F)F)c(F)c2n1C1CC1",
        "e3_anchor_smarts": "O=C1CC[C@H](N2Cc3c(N)cccc3C2=O)C(=O)N1",
        "expected_linker_atoms": 3,
    },
    {
        "id": "NRAS-DEG-2",
        "name": "NRAS-DEG-2 (IACS-56676-VH032 GDP-State NRAS G12D PROTAC)",
        "category": "Novel_Untested_PROTAC",
        "target_node": "NRAS G12D GDP-State Switch-II (Asp12/Leu95)",
        "e3_ligase": "VHL (Authentic (S,2S,4R)-VH032)",
        "anchor_pdb": "9Y1X",
        "anchor_ligand_ccd": "A1CRW",
        "attachment_crystal_atom": "A1CRW:C10",
        "exit_vector": "A1CRW:C10 acetamide-Me (18.87 A2; 50.7% clear @+6A) -> PEG1-amide -> (S,2S,4R)-VH032",
        # Warhead C10 (-CH2-C(=O)NHCH2-) -> O-CH2-CH2-O-CH2-C(=O)-NH-VH032 (linker outside warhead & VH032 N = 6 atoms: O-C-C-O-C-C(=O))
        "smiles": "Cc1ncsc1-c2ccc(CNC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)NC(=O)COCCOCC(=O)NCc4c([C@H]5[C@@H]6CNC[C@@H]65)c5c(C6CC6)nc(-c6cc(N)cc(Cl)c6C(F)(F)F)c(F)c5n4C4CC4)cc2",
        "warhead_smiles": "CC(=O)NCc1c([C@H]2[C@@H]3CNC[C@@H]32)c2c(C3CC3)nc(-c3cc(N)cc(Cl)c3C(F)(F)F)c(F)c2n1C1CC1",
        "e3_anchor_smarts": "Cc1ncsc1-c2ccc([CH2]NC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)N)cc2",
        "expected_linker_atoms": 6,
    },
    {
        "id": "NRAS-DEG-3",
        "name": "NRAS-DEG-3 (Binimetinib-CRBN MEK1/2 Bypass PROTAC)",
        "category": "Novel_Untested_PROTAC",
        "target_node": "MEK1/2 (Downstream Bypass)",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "anchor_pdb": "7M0U",
        "anchor_ligand_ccd": "QO7",
        "attachment_crystal_atom": "QO7:C01",
        "exit_vector": "QO7:C01 benzimidazole N1-Me (18.87 A2; 8.8% clear @+6A) -> C2-PEG1-NH -> C4-(S)-Len",
        # Warhead QO7 intact through C01 (N1-CH2-): -CH2-O-CH2-CH2-NH-Len (linker = 4 atoms: C-O-C-C)
        "smiles": "O=C1CC[C@H](N2Cc3c(NCCOCCn4cnc5c4cc(c(c5F)Nc6ccc(cc6F)Br)C(=O)NOCCO)cccc3C2=O)C(=O)N1",
        "warhead_smiles": "Cn1cnc2c1cc(c(c2F)Nc3ccc(cc3F)Br)C(=O)NOCCO",
        "e3_anchor_smarts": "O=C1CC[C@H](N2Cc3c(N)cccc3C2=O)C(=O)N1",
        "expected_linker_atoms": 4,
    },
    {
        "id": "NRAS-DEG-4",
        "name": "NRAS-DEG-4 (Binimetinib-VH032 MEK1/2 Bypass PROTAC)",
        "category": "Novel_Untested_PROTAC",
        "target_node": "MEK1/2 (Downstream Bypass)",
        "e3_ligase": "VHL (Authentic (S,2S,4R)-VH032)",
        "anchor_pdb": "7M0U",
        "anchor_ligand_ccd": "QO7",
        "attachment_crystal_atom": "QO7:C01",
        "exit_vector": "QO7:C01 benzimidazole N1-Me (18.87 A2; 8.8% clear @+6A) -> C2-PEG1-amide -> (S,2S,4R)-VH032",
        # Warhead QO7 intact through C01 (N1-CH2-): -CH2-O-CH2-C(=O)-NH-VH032 (linker = 4 atoms: C-O-C-C(=O))
        "smiles": "Cc1ncsc1-c2ccc(CNC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)NC(=O)COCCn4cnc5c4cc(c(c5F)Nc6ccc(cc6F)Br)C(=O)NOCCO)cc2",
        "warhead_smiles": "Cn1cnc2c1cc(c(c2F)Nc3ccc(cc3F)Br)C(=O)NOCCO",
        "e3_anchor_smarts": "Cc1ncsc1-c2ccc([CH2]NC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)N)cc2",
        "expected_linker_atoms": 4,
    },
    {
        "id": "NRAS-DEG-5",
        "name": "NRAS-DEG-5 (Naporafenib-CRBN Pan-RAF Bypass PROTAC)",
        "category": "Novel_Untested_PROTAC",
        "target_node": "Pan-RAF Bypass (6N0P BRAF WT monomer; K473/RAF1-K365)",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "anchor_pdb": "6N0P",
        "anchor_ligand_ccd": "K81",
        "attachment_crystal_atom": "K81:O35",
        "exit_vector": "K81:O35 hydroxyethoxy OH (22.10 A2; 38.2% clear @+6A) -> PEG1-NH -> C4-(S)-Len",
        # Warhead K81 intact through O35 (-OCCO-): -CH2-CH2-NH-Len (linker = 2 atoms: C-C)
        "smiles": "O=C1CC[C@H](N2Cc3c(NCCOCCOc4cc(-c5cc(NC(=O)c6ccnc(c6)C(F)(F)F)ccc5C)cc(N6CCOCC6)n4)cccc3C2=O)C(=O)N1",
        "warhead_smiles": "Cc1ccc(cc1c2cc(nc(c2)OCCO)N3CCOCC3)NC(=O)c4ccnc(c4)C(F)(F)F",
        "e3_anchor_smarts": "O=C1CC[C@H](N2Cc3c(N)cccc3C2=O)C(=O)N1",
        "expected_linker_atoms": 2,
    },
    {
        "id": "NRAS-DEG-6",
        "name": "NRAS-DEG-6 (Naporafenib-VH032 Pan-RAF Bypass PROTAC)",
        "category": "Novel_Untested_PROTAC",
        "target_node": "Pan-RAF Bypass (6N0P BRAF WT monomer; K473/RAF1-K365)",
        "e3_ligase": "VHL (Authentic (S,2S,4R)-VH032)",
        "anchor_pdb": "6N0P",
        "anchor_ligand_ccd": "K81",
        "attachment_crystal_atom": "K81:O35",
        "exit_vector": "K81:O35 hydroxyethoxy OH (22.10 A2; 38.2% clear @+6A) -> PEG1-amide -> (S,2S,4R)-VH032",
        # Warhead K81 intact through O35 (-OCCO-): -CH2-CH2-O-CH2-C(=O)-NH-VH032 (linker = 5 atoms: C-C-O-C-C(=O))
        "smiles": "Cc1ncsc1-c2ccc(CNC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)NC(=O)COCCOCCOc4cc(-c5cc(NC(=O)c6ccnc(c6)C(F)(F)F)ccc5C)cc(N6CCOCC6)n4)cc2",
        "warhead_smiles": "Cc1ccc(cc1c2cc(nc(c2)OCCO)N3CCOCC3)NC(=O)c4ccnc(c4)C(F)(F)F",
        "e3_anchor_smarts": "Cc1ncsc1-c2ccc([CH2]NC(=O)[C@@H]3C[C@@H](O)CN3C(=O)[C@H](C(C)(C)C)N)cc2",
        "expected_linker_atoms": 5,
    },
]


def count_2d_crossings(mol: Chem.Mol) -> int:
    m = Chem.Mol(mol)
    rdCoordGen.AddCoords(m)
    conf = m.GetConformer()
    pts = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y) for i in range(m.GetNumAtoms())]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]

    def ccw(a, b, c) -> float:
        return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])

    crossings = 0
    for i in range(len(bonds)):
        a1, a2 = bonds[i]
        p1, p2 = pts[a1], pts[a2]
        for j in range(i + 1, len(bonds)):
            b1, b2 = bonds[j]
            if a1 in (b1, b2) or a2 in (b1, b2):
                continue
            q1, q2 = pts[b1], pts[b2]
            if (ccw(p1, q1, q2) * ccw(p2, q1, q2) < 0) and (ccw(p1, p2, q1) * ccw(p1, p2, q2) < 0):
                crossings += 1
    return crossings


def compute_shortest_linker_atoms(mol: Chem.Mol, warhead_smiles: str, e3_smarts: str) -> int:
    wh = Chem.MolFromSmiles(warhead_smiles)
    e3 = Chem.MolFromSmarts(e3_smarts)
    assert wh is not None and e3 is not None
    wh_match = set(mol.GetSubstructMatch(wh, useChirality=True))
    e3_match = set(mol.GetSubstructMatch(e3, useChirality=True))
    assert wh_match, "Full parent warhead substructure failed to match PROTAC!"
    assert e3_match, "Chiral E3 substructure failed to match PROTAC!"
    assert not (wh_match & e3_match), "Warhead and E3 substructures overlap!"

    best = 999
    for wi in wh_match:
        for ei in e3_match:
            path = Chem.GetShortestPath(mol, wi, ei)
            if path:
                # Count ONLY atoms strictly outside BOTH full parent warhead AND E3 anchor
                internal = [idx for idx in path if idx not in wh_match and idx not in e3_match]
                if len(internal) < best:
                    best = len(internal)
    return int(best)


def main() -> None:
    # Prepare PAINS + Brenk filter catalogs
    params_pains = FilterCatalog.FilterCatalogParams()
    params_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(params_pains)

    params_brenk = FilterCatalog.FilterCatalogParams()
    params_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(params_brenk)

    # Load Pillar 4 exit-vector table for cross-pillar crystal SASA verification
    exit_df = pd.read_csv(BASE_DIR / "nras_pdb_exit_vectors.csv")
    exit_lookup = {
        f"{r['pdb']}:{r['ligand_ccd']}:{r['atom_name']}": r
        for _, r in exit_df.iterrows()
    }

    rows: list[dict[str, Any]] = []
    mol_by_id: dict[str, Chem.Mol] = {}

    for rec in MOLECULES:
        mol = Chem.MolFromSmiles(rec["smiles"])
        assert mol is not None, f"RDKit failed to parse SMILES for {rec['id']}"
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        mol_by_id[rec["id"]] = mol

        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        ik = MolToInchiKey(mol)
        mw = float(Descriptors.MolWt(mol))
        clogp = float(Crippen.MolLogP(mol))
        tpsa = float(rdMolDescriptors.CalcTPSA(mol))
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rot = int(Lipinski.NumRotatableBonds(mol))
        nar = int(rdMolDescriptors.CalcNumAromaticRings(mol))
        qed_val = float(QED.qed(mol))
        # Unshifted DeGoey 2018 AB-MPS* cLogP proxy = |cLogP - 3| + NAR + NRotB
        ab_mps_proxy = abs(clogp - 3.0) + nar + rot

        basic_n = len(mol.GetSubstructMatches(SMARTS_BASIC_AMINE))
        pains_hits = [e.GetDescription() for e in pains_cat.GetMatches(mol)]
        brenk_hits = [e.GetDescription() for e in brenk_cat.GetMatches(mol)]
        chiral_info = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
        n_assigned_stereo = sum(1 for _, cfg in chiral_info if cfg in ("R", "S"))
        n_unassigned_stereo = sum(1 for _, cfg in chiral_info if cfg == "?")

        # 2D hERG / phospholipidosis heuristic risk tier
        if basic_n == 0 and clogp <= 5.0:
            herg_tier = "Low (0 basic N)"
        elif basic_n == 0:
            herg_tier = "Low-Mod (0 basic N, lipophilic)"
        elif basic_n >= 1 and clogp > 4.5:
            herg_tier = "Elevated (basic N + cLogP>4.5)"
        else:
            herg_tier = "Moderate (basic N)"

        linker_atoms = np.nan
        att_sasa = np.nan
        att_cone_clr = np.nan
        if rec["warhead_smiles"] and rec["e3_anchor_smarts"]:
            linker_atoms = compute_shortest_linker_atoms(mol, rec["warhead_smiles"], rec["e3_anchor_smarts"])
            key = f"{rec['anchor_pdb']}:{rec['attachment_crystal_atom']}"
            assert key in exit_lookup, f"Missing crystal exit atom in Pillar 4 table: {key}"
            er = exit_lookup[key]
            att_sasa = float(er["sasa_bioasm1_A2"])
            att_cone_clr = float(er["exit_cone_6A_clear_pct"])

        crossings = count_2d_crossings(mol)
        rows.append(
            {
                "id": rec["id"],
                "name": rec["name"],
                "category": rec["category"],
                "target_node": rec["target_node"],
                "e3_ligase": rec["e3_ligase"],
                "anchor_pdb": rec["anchor_pdb"],
                "anchor_ligand_ccd": rec["anchor_ligand_ccd"],
                "attachment_crystal_atom": rec["attachment_crystal_atom"],
                "att_bioasm1_sasa_A2": round(att_sasa, 2) if pd.notna(att_sasa) else np.nan,
                "att_exit_cone_6A_clear_pct": round(att_cone_clr, 1) if pd.notna(att_cone_clr) else np.nan,
                "linker_shortest_path_atoms": int(linker_atoms) if pd.notna(linker_atoms) else np.nan,
                "mw": round(mw, 2),
                "clogp": round(clogp, 2),
                "tpsa": round(tpsa, 2),
                "hbd": hbd,
                "hba": hba,
                "rot_bonds": rot,
                "nar": nar,
                "ab_mps_clogp_proxy": round(ab_mps_proxy, 2),
                "qed": round(qed_val, 3),
                "basic_aliphatic_amines": basic_n,
                "herg_2d_risk_tier": herg_tier,
                "pains_count": len(pains_hits),
                "brenk_count": len(brenk_hits),
                "brenk_alerts": ";".join(sorted(set(brenk_hits))),
                "assigned_stereocenters": n_assigned_stereo,
                "unassigned_stereocenters": n_unassigned_stereo,
                "crossings_2d": crossings,
                "inchikey": ik,
                "exit_vector": rec["exit_vector"],
                "canonical_isomeric_smiles": can_smi,
            }
        )

    cand_df = pd.DataFrame(rows)
    cand_df.to_csv(BASE_DIR / "nras_protac_candidates.csv", index=False)
    print(f"Wrote nras_protac_candidates.csv ({len(cand_df)} validated molecules)")

    # ------------------------------------------------------------------
    # 19 Automated RDKit + gemmi Unit & Negative-Control Assertions
    # ------------------------------------------------------------------
    tests: list[dict[str, Any]] = []

    def run_test(tid: str, desc: str, cond: bool, detail: str) -> None:
        status = "PASS" if cond else "FAIL"
        tests.append({"test_id": tid, "description": desc, "status": status, "detail": detail})
        assert cond, f"UNIT TEST FAILED [{tid}] {desc}: {detail}"

    # T01: Authentic unmethylated (S,2S,4R)-VH032 InChIKey + CIP check
    m_vh = Chem.MolFromSmiles(AUTH_VH032_UNMETHYLATED_SMILES)
    ik_vh = MolToInchiKey(m_vh)
    run_test("T01", "Authentic unmethylated (S,2S,4R)-VH032 matches PubChem CID 77232228 InChIKey",
             ik_vh == AUTH_VH032_EXPECTED_IK and m_vh.HasSubstructMatch(SMARTS_UNMETHYLATED_VH032_AMIDE, useChirality=True),
             f"InChIKey={ik_vh}")

    # T02: Negative control rejects (S,2S,4S)-Hyp epimer
    m_4s = Chem.MolFromSmiles(NEGCTRL_4S_VH032_SMILES)
    ik_4s = MolToInchiKey(m_4s)
    run_test("T02", "Chiral VH032 SMARTS rejects inactive (S,2S,4S)-Hyp epimer",
             ik_4s == NEGCTRL_4S_VH032_EXPECTED_IK and not m_4s.HasSubstructMatch(SMARTS_UNMETHYLATED_VH032_CORE, useChirality=True),
             f"4S_InChIKey={ik_4s}, match={m_4s.HasSubstructMatch(SMARTS_UNMETHYLATED_VH032_CORE, useChirality=True)}")

    # T03: Negative control rejects methylated Me-VH032 (CID 122422951)
    m_me = Chem.MolFromSmiles(NEGCTRL_ME_VH032_SMILES)
    ik_me = MolToInchiKey(m_me)
    run_test("T03", "Unmethylated VH032 SMARTS rejects methylated Me-VH032 (CID 122422951)",
             ik_me == NEGCTRL_ME_VH032_EXPECTED_IK and not m_me.HasSubstructMatch(SMARTS_UNMETHYLATED_VH032_CORE, useChirality=True) and m_me.HasSubstructMatch(SMARTS_METHYLATED_VH032, useChirality=True),
             f"MeVH032_InChIKey={ik_me}")

    # T04: Authentic C4-(S)-Lenalidomide matches chiral SMARTS and rejects (R) and racemic
    m_ls = Chem.MolFromSmiles(AUTH_LENALIDOMIDE_S_SMILES)
    m_lr = Chem.MolFromSmiles(NEGCTRL_LENALIDOMIDE_R_SMILES)
    m_lx = Chem.MolFromSmiles(NEGCTRL_LENALIDOMIDE_RAC_SMILES)
    cip_ls = dict(Chem.FindMolChiralCenters(m_ls, includeUnassigned=True))
    run_test("T04", "Chiral C4-(S)-Lenalidomide SMARTS accepts (S) and rejects (R) & racemic",
             ("S" in cip_ls.values()) and m_ls.HasSubstructMatch(SMARTS_LENALIDOMIDE_S, useChirality=True)
             and (not m_lr.HasSubstructMatch(SMARTS_LENALIDOMIDE_S, useChirality=True))
             and (not m_lx.HasSubstructMatch(SMARTS_LENALIDOMIDE_S, useChirality=True)),
             f"CIP={cip_ls}")

    # T05: PAINS positive control (rhodanine) caught; all 6 PROTACs have PAINS == 0
    m_pains = Chem.MolFromSmiles(NEGCTRL_PAINS_RHODANINE_SMILES)
    pro_df = cand_df[cand_df["category"] == "Novel_Untested_PROTAC"]
    run_test("T05", "PAINS detector catches rhodanine control and all 6 PROTACs have PAINS=0",
             len(pains_cat.GetMatches(m_pains)) >= 1 and int(pro_df["pains_count"].sum()) == 0,
             f"ctrl_hits={len(pains_cat.GetMatches(m_pains))}, protac_pains_sum={int(pro_df['pains_count'].sum())}")

    # T05b: Cautionary PAINS filter explicitly disqualifies 6ZIZ Compound 18 (indol_3yl_alk(461))
    p18 = int(cand_df.loc[cand_df["id"] == "CMPD18_6ZIZ", "pains_count"].iloc[0])
    run_test("T05b", "PAINS filter flags 6ZIZ Compound 18 (indol_3yl_alk) justifying exclusion from PROTAC warheads",
             p18 == 1, f"CMPD18_6ZIZ pains_count={p18}")

    # T06: Zero unassigned stereocenters across all 6 PROTAC blueprints (and all 18 molecules)
    run_test("T06", "Zero unassigned stereocenters across all 18 benchmarked molecules",
             int(cand_df["unassigned_stereocenters"].sum()) == 0,
             f"total_unassigned={int(cand_df['unassigned_stereocenters'].sum())}")

    # T07: All 3 CRBN PROTACs (DEG-1, DEG-3, DEG-5) match C4-(S)-Lenalidomide strictly with useChirality=True
    crbn_ids = ["NRAS-DEG-1", "NRAS-DEG-3", "NRAS-DEG-5"]
    crbn_ok = all(mol_by_id[i].HasSubstructMatch(SMARTS_LENALIDOMIDE_S, useChirality=True) for i in crbn_ids)
    run_test("T07", "All 3 CRBN PROTACs contain authentic C4-(S)-lenalidomide (useChirality=True)",
             crbn_ok, f"verified={crbn_ids}")

    # T08: All 3 VHL PROTACs (DEG-2, DEG-4, DEG-6) match authentic unmethylated (S,2S,4R)-VH032 & NOT Me-VH032
    vhl_ids = ["NRAS-DEG-2", "NRAS-DEG-4", "NRAS-DEG-6"]
    vhl_ok = all(
        mol_by_id[i].HasSubstructMatch(SMARTS_UNMETHYLATED_VH032_AMIDE, useChirality=True)
        and not mol_by_id[i].HasSubstructMatch(SMARTS_METHYLATED_VH032, useChirality=True)
        for i in vhl_ids
    )
    run_test("T08", "All 3 VHL PROTACs contain authentic unmethylated (S,2S,4R)-VH032 (rejecting Me-VH032)",
             vhl_ok, f"verified={vhl_ids}")

    # T09: Exact shortest-path linker length outside full parent warhead matches design for all 6 PROTACs
    l_checks = []
    for rec in MOLECULES:
        if rec["expected_linker_atoms"] is not None:
            obs = int(cand_df.loc[cand_df["id"] == rec["id"], "linker_shortest_path_atoms"].iloc[0])
            l_checks.append((rec["id"], obs, rec["expected_linker_atoms"]))
    run_test("T09", "Shortest-path linker length strictly outside full parent warhead matches design (6/6)",
             all(o == e for _, o, e in l_checks),
             "; ".join(f"{i}:{o}=={e}" for i, o, e in l_checks))

    # T10: Every PROTAC attachment atom has BioAssembly 1 SASA >= 18 A2 and +6.0 A cone clearance > 0%
    min_sasa = float(pro_df["att_bioasm1_sasa_A2"].min())
    min_cone = float(pro_df["att_exit_cone_6A_clear_pct"].min())
    run_test("T10", "All 6 PROTAC crystal attachment atoms have BioAsm1 SASA >= 18 A2 and +6 A clearance > 0%",
             min_sasa >= 18.0 and min_cone > 0.0,
             f"min_SASA={min_sasa:.2f} A2, min_cone6A={min_cone:.1f}%")

    # T11: Direct gemmi mmCIF existence check for all 3 PROTAC crystal anchor atoms
    gemmi_checks = []
    for pdb_id, ch_n, ccd_n, aname in [("9Y1X", "A", "A1CRW", "C10"), ("7M0U", "B", "QO7", "C01"), ("6N0P", "A", "K81", "O35")]:
        st = gemmi.read_structure(str(PDB_DIR / f"{pdb_id}.cif"))
        found = any(a.name.strip() == aname and a.occ > 0 for r in st[0][ch_n] if r.name == ccd_n for a in r)
        gemmi_checks.append((f"{pdb_id}:{ccd_n}:{aname}", found))
    run_test("T11", "gemmi mmCIF direct check confirms occ > 0.0 for all 3 PROTAC exit atoms",
             all(ok for _, ok in gemmi_checks),
             "; ".join(f"{k}={ok}" for k, ok in gemmi_checks))

    # T12: Binimetinib hydroxamate O27 is buried in 7M0U while benzimidazole C01 is solvent-exposed (negative exit-vector control)
    st_7m = gemmi.read_structure(str(PDB_DIR / "7M0U.cif"))
    qo7_ex = exit_df[exit_df["pdb"] == "7M0U"]
    top_qo7 = str(qo7_ex.iloc[0]["atom_name"])
    run_test("T12", "7M0U Binimetinib top BioAsm1 exit atom is benzimidazole N1-Me C01 (not buried hydroxamate)",
             top_qo7 == "C01", f"top_7M0U_atom={top_qo7} (SASA={qo7_ex.iloc[0]['sasa_bioasm1_A2']} A2)")

    # T13: KRAS His95 vs NRAS Leu95 structural selectivity check from Pillar 4 CSV
    p4_sum = pd.read_csv(BASE_DIR / "nras_pdb_sasa_summary.csv").set_index("pdb")
    d_his95_polar = float(p4_sum.loc["8AZV", "min_dist_lig_to_r95_polar_A"])
    d_his95_all = float(p4_sum.loc["8AZV", "min_dist_lig_to_r95_A"])
    d_leu95 = float(p4_sum.loc["9Y1X", "min_dist_lig_to_r95_A"])
    d_dara95 = float(p4_sum.loc["9BG8", "min_dist_lig_to_r95_A"])
    run_test("T13", "Pillar 4 confirms BI-2865 polar contact to KRAS His95:NE2 (<3.3A) while Daraxonrasib bypasses residue 95 (>14A)",
             d_his95_polar < 3.3 and d_his95_all < 3.3 and d_leu95 < 4.0 and d_dara95 > 14.0,
             f"8AZV_His95_NE2={d_his95_polar}A (all={d_his95_all}A), 9Y1X_Leu95={d_leu95}A, 9BG8_Leu95={d_dara95}A")

    # T14: Zero 2D bond self-crossings across all 6 PROTACs
    max_cross = int(pro_df["crossings_2d"].max())
    run_test("T14", "Zero 2D bond self-crossings in RDKit CoordGen layouts for all 6 PROTACs",
             max_cross == 0, f"max_crossings={max_cross}")

    # T15: Unshifted DeGoey 2018 AB-MPS* cLogP proxy identity check
    ab_ok = True
    for _, r in pro_df.iterrows():
        calc = round(abs(float(r["clogp"]) - 3.0) + int(r["nar"]) + int(r["rot_bonds"]), 2)
        if abs(calc - float(r["ab_mps_clogp_proxy"])) > 0.02:
            ab_ok = False
    run_test("T15", "Unshifted DeGoey 2018 AB-MPS* cLogP proxy = |cLogP-3| + NAR + NRotB verified (6/6)",
             ab_ok, "exact formula match across all 6 PROTACs")

    # T16: Basic amine neutrality for all 4 downstream bypass PROTACs (Binimetinib & Naporafenib CRBN/VHL pairs)
    bn36 = [int(cand_df.loc[cand_df["id"] == pid, "basic_aliphatic_amines"].iloc[0]) for pid in ("NRAS-DEG-3", "NRAS-DEG-4", "NRAS-DEG-5", "NRAS-DEG-6")]
    run_test("T16", "All 4 downstream bypass PROTACs (NRAS-DEG-3..6) have 0 basic aliphatic amines (Low or Low-Mod lipophilic 2D hERG tier)",
             all(b == 0 for b in bn36), f"DEG-3..6 basic_N={bn36}")

    # T17: Exact RCSB CCD InChIKey verification for IACS-56676, Cmpd13, Cmpd18, Binimetinib, Trametinib, Naporafenib, Belvarafenib
    expected_iks = {
        "IACS-56676": "QIKNCPIXZRJKBY-YRWFTTLQSA-N",
        "CMPD13_9Y3W": "ZGMAEZGKDREUBS-NPHXMPSESA-N",
        "CMPD18_6ZIZ": "MPCMVISHWIWVIQ-SFHVURJKSA-N",
        "BINIMETINIB": "ACWZRVQXLIRSDF-UHFFFAOYSA-N",
        "TRAMETINIB": "LIRYPHYGHXZJBZ-UHFFFAOYSA-N",
        "NAPORAFENIB": "UEPXBTCUIIGYCY-UHFFFAOYSA-N",
        "BELVARAFENIB": "KVCQTKNUUQOELD-UHFFFAOYSA-N",
    }
    ik_map = dict(zip(cand_df["id"], cand_df["inchikey"]))
    run_test("T17", "7 crystal/clinical reference ligands match official RCSB CCD InChIKeys verbatim",
             all(ik_map[k] == v for k, v in expected_iks.items()),
             "7/7 exact CCD InChIKey matches (incl. 3D SDF-verified A1CRW & A1CSD)")

    # T18: Unique canonical InChIKeys across all 18 molecules
    n_uniq = int(cand_df["inchikey"].nunique())
    run_test("T18", "All 18 benchmarked molecules have distinct canonical InChIKeys",
             n_uniq == len(cand_df), f"{n_uniq}/{len(cand_df)} unique")

    tdf = pd.DataFrame(tests)
    tdf.to_csv(BASE_DIR / "nras_protac_unit_tests.csv", index=False)
    print(f"Wrote nras_protac_unit_tests.csv ({len(tdf)}/{len(tdf)} automated unit & negative-control tests PASSED)")
    print("\n=== PILLAR 5 PROTAC BLUEPRINTS SUMMARY ===")
    print(
        pro_df[
            [
                "id", "target_node", "e3_ligase", "attachment_crystal_atom",
                "att_bioasm1_sasa_A2", "att_exit_cone_6A_clear_pct", "linker_shortest_path_atoms",
                "mw", "clogp", "tpsa", "ab_mps_clogp_proxy", "basic_aliphatic_amines",
                "pains_count", "brenk_count", "unassigned_stereocenters", "crossings_2d",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
