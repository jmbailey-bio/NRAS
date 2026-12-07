#!/usr/bin/env python3
"""Pillar 4: Atomic-Resolution 16-Structure 3D Atlas, Leu95 vs His95 Selectivity Forensics,
and Dynamic gemmi Lattice-Packing 160-Point Fibonacci Shrake-Rupley SASA for Human NRAS
(UniProt P01111) and Orthogonal MAPK-Bypass Co-Complexes.

Structures (16 experimental human X-ray crystal structures, 1.05-3.34 A):
  1. Direct NRAS states & mutants: 3CON (WT-GDP), 5UHV (WT-GppNHp), 8VM2 (Q61K-GTP), 6E6H (G13D-GppNHp)
  2. NRAS-SHOC2 synthetic-lethal complex: 9BTM (NRAS Q61R-GTP + SHOC2 80-582)
  3. Clinical RAS(ON) CypA tri-complexes: 9BG8 (Q61R + Daraxonrasib A1AHB), 9BG3 (Q61K + A1AHB),
     9BGD (Q61L + A1AHB), 8TBI (WT + RMC-7977 ZNI)
  4. Direct small-molecule NRAS binders: 9Y1X (NRAS G12D/C118S + GDP + IACS-56676 A1CRW, Feb 2026),
     9Y3W (NRAS G12D/C118S + GDP + Cmpd 13 A1CSD, Feb 2026), 6ZIZ (NRAS Q61R + GTP + Cmpd 18 EZZ)
  5. Isoform selectivity comparator: 8AZV (KRAS WT + GDP + BI-2865 OFU, His95 H-bond benchmark)
  6. Orthogonal downstream bypass targets: 7M0U (BRAF:MEK1 + Binimetinib QO7),
     7JUX (KSR1:MEK1 + Trametinib QOM), 6N0P (BRAF + Naporafenib/LXH254 K81)

Strict Structural Hygiene:
  - Excludes ALL occ == 0.0 atoms from targets and occluding environments.
  - Excludes hydrogens and secondary altlocs (primary highest-occupancy conformer only).
  - Computes 160-point Fibonacci Shrake-Rupley SASA (1.40 A probe) across:
      (a) Isolated target chain (+ bound ligand),
      (b) Deposited Biological Assembly 1 (via gemmi.make_assembly),
      (c) Dynamic gemmi fractional-coordinate crystallographic lattice within 14 A.
  - Evaluates +6.0 A steric exit-cone clearance directly from EACH actual candidate
    PROTAC attachment atom (never a proxy neighbor) and enumerates strict occ > 0.0
    resolved-NZ surface lysines (SC SASA >= 40 A2) within 30 A.

Zero hardcoded local paths; 100% deterministic offline replay from .cache/pdb/.
"""

from __future__ import annotations

import math
import os
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = Path(os.environ.get("NRAS_CACHE_DIR", str(BASE_DIR / ".cache")))
PDB_DIR = CACHE_DIR / "pdb"

PROBE_RADIUS = 1.40
N_SPHERE_PTS = 160
CRYSTAL_CUTOFF = 14.0

VDW_RADII: dict[str, float] = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "ZN": 1.39,
    "MG": 1.73, "CA": 1.97, "FE": 1.40, "SE": 1.90,
}

SOLVENT_IONS = {
    "HOH", "WAT", "SO4", "PO4", "GOL", "EDO", "CL", "NA", "K", "DMS",
    "PEG", "PG4", "PG0", "1PE", "ACT", "CIT", "FMT", "MES", "TRS",
    "MPD", "SCN", "BME", "UNX", "BTB", "FLC", "CA", "ZN",
}

LIGAND_CCDS = {"A1AHB", "ZNI", "A1CRW", "A1CSD", "EZZ", "OFU", "QO7", "QOM", "K81", "V1Y"}
NUCLEOTIDES = {"GDP", "GTP", "GNP", "ANP", "ACP", "ATP", "MG"}

STRUCTURES: list[dict[str, Any]] = [
    {"pdb": "3CON", "group": "NRAS_Apo_State", "target_chain": "A", "lig_chain": None, "ligand": None, "engineered_muts": "None (WT)", "note": "Human NRAS WT-GDP (Switch-II aa 61-71 disordered)"},
    {"pdb": "5UHV", "group": "NRAS_Apo_State", "target_chain": "A", "lig_chain": None, "ligand": None, "engineered_muts": "None (WT)", "note": "Human NRAS WT-GppNHp (active GTP-analog state)"},
    {"pdb": "8VM2", "group": "NRAS_Mutant_State", "target_chain": "A", "lig_chain": None, "ligand": None, "engineered_muts": "Q61K (oncogenic)", "note": "Human NRAS Q61K-GTP (dominant melanoma allele; neo-K61)"},
    {"pdb": "6E6H", "group": "NRAS_Mutant_State", "target_chain": "A", "lig_chain": None, "ligand": None, "engineered_muts": "G13D (oncogenic)", "note": "Human NRAS G13D-GppNHp (Switch-II aa 61-68 disordered)"},
    {"pdb": "9BTM", "group": "NRAS_SHOC2_Complex", "target_chain": "A", "lig_chain": None, "ligand": None, "engineered_muts": "Q61R (oncogenic)", "note": "Human NRAS Q61R-GTP + SHOC2 (aa 86-576; Rank #1 DepMap co-dep)"},
    {"pdb": "9BG8", "group": "RAS_ON_TriComplex", "target_chain": "A", "lig_chain": "C", "ligand": "A1AHB", "engineered_muts": "Q61R (oncogenic)", "note": "NRAS Q61R-GNP + CypA + Daraxonrasib (RMC-6236, A1AHB)"},
    {"pdb": "9BG3", "group": "RAS_ON_TriComplex", "target_chain": "A", "lig_chain": "C", "ligand": "A1AHB", "engineered_muts": "Q61K (oncogenic)", "note": "NRAS Q61K-GNP + CypA + Daraxonrasib (RMC-6236, A1AHB)"},
    {"pdb": "9BGD", "group": "RAS_ON_TriComplex", "target_chain": "A", "lig_chain": "C", "ligand": "A1AHB", "engineered_muts": "Q61L (oncogenic)", "note": "NRAS Q61L-GNP + CypA + Daraxonrasib (RMC-6236, A1AHB)"},
    {"pdb": "8TBI", "group": "RAS_ON_TriComplex", "target_chain": "A", "lig_chain": "C", "ligand": "ZNI", "engineered_muts": "None (WT)", "note": "NRAS WT-GNP + CypA + RMC-7977 (ZNI)"},
    {"pdb": "9Y1X", "group": "Direct_NRAS_SwitchII", "target_chain": "A", "lig_chain": "A", "ligand": "A1CRW", "engineered_muts": "G12D + C118S (engineered)", "note": "NRAS G12D(C118S)-GDP + IACS-56676 (A1CRW; GDP-OFF Asp12/Leu95 Switch-II binder)"},
    {"pdb": "9Y3W", "group": "Direct_NRAS_SwitchII", "target_chain": "A", "lig_chain": "A", "ligand": "A1CSD", "engineered_muts": "G12D + C118S (engineered)", "note": "NRAS G12D(C118S)-GDP + Compound 13 (A1CSD; GDP-OFF Asp12/Leu95 Switch-II binder)"},
    {"pdb": "6ZIZ", "group": "Direct_NRAS_Allosteric", "target_chain": "A", "lig_chain": "A", "ligand": "EZZ", "engineered_muts": "Q61R + C118S (sequence conflict)", "note": "NRAS Q61R(C118S)-GTP + Compound 18 (EZZ; Switch-I/II allosteric pocket; PAINS)"},
    {"pdb": "8AZV", "group": "KRAS_His95_Comparator", "target_chain": "A", "lig_chain": "A", "ligand": "OFU", "engineered_muts": "C118S, R151G, E153D (KRAS engineered)", "note": "KRAS(C118S/R151G/E153D)-GDP + BI-2865 (OFU; His95 NE2 polar contact comparator)"},
    {"pdb": "7M0U", "group": "Downstream_MEK1", "target_chain": "B", "lig_chain": "B", "ligand": "QO7", "engineered_muts": "BRAF WT kinase : MEK1(S218A, S222A)", "note": "BRAF:MEK1(S218A/S222A) + AMP-PNP + Binimetinib (QO7)"},
    {"pdb": "7JUX", "group": "Downstream_MEK1", "target_chain": "C", "lig_chain": "C", "ligand": "QOM", "engineered_muts": "KSR1(D898E conflict) : MEK1 (chains A+C in BioAsm1)", "note": "KSR1(D898E):MEK1 + AMP-PNP + Trametinib (QOM; trimeric metadata, chains A+C)"},
    {"pdb": "6N0P", "group": "Downstream_PanRAF", "target_chain": "A", "lig_chain": "A", "ligand": "K81", "engineered_muts": "BRAF WT Arg509 monomer (BioAsm1 chain A)", "note": "BRAF WT (Arg509) kinase monomer + Naporafenib (LXH254, K81)"},
]


def fibonacci_sphere(n: int = N_SPHERE_PTS) -> np.ndarray:
    idx = np.arange(n, dtype=float)
    z = 1.0 - (2.0 * idx + 1.0) / n
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = idx * math.pi * (3.0 - math.sqrt(5.0))
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], axis=1)


UNIT_SPHERE = fibonacci_sphere(N_SPHERE_PTS)


def atom_vdw(el_name: str) -> float:
    return VDW_RADII.get(el_name.upper(), 1.70)


def filter_primary_atoms(res: gemmi.Residue) -> tuple[list[gemmi.Atom], int]:
    by_name: dict[str, gemmi.Atom] = {}
    n_zero_occ = 0
    for a in res:
        if a.element.is_hydrogen:
            continue
        if a.occ <= 0.0:
            n_zero_occ += 1
            continue
        prev = by_name.get(a.name)
        if prev is None or a.occ > prev.occ or (a.occ == prev.occ and a.altloc in ("\x00", "", " ", "A")):
            by_name[a.name] = a
    return list(by_name.values()), n_zero_occ


def collect_model_atoms(
    model: gemmi.Model,
    allowed_chains: set[str] | None = None,
    include_ligands: bool = True,
) -> tuple[np.ndarray, np.ndarray, int]:
    coords = []
    radii = []
    zero_occ = 0
    for ch in model:
        if allowed_chains is not None and ch.name not in allowed_chains:
            continue
        for res in ch:
            rn = res.name.upper()
            if rn in SOLVENT_IONS:
                continue
            if (not include_ligands) and (rn in LIGAND_CCDS):
                continue
            atoms, zc = filter_primary_atoms(res)
            zero_occ += zc
            for a in atoms:
                coords.append([a.pos.x, a.pos.y, a.pos.z])
                radii.append(atom_vdw(a.element.name))
    if not coords:
        return np.zeros((0, 3), dtype=float), np.zeros((0,), dtype=float), zero_occ
    return np.asarray(coords, dtype=float), np.asarray(radii, dtype=float), zero_occ


def build_dynamic_crystal_env(
    st: gemmi.Structure,
    target_coords: np.ndarray,
    cutoff: float = CRYSTAL_CUTOFF,
) -> tuple[np.ndarray, np.ndarray, int]:
    asu_coords, asu_radii, _ = collect_model_atoms(st[0], allowed_chains=None, include_ligands=True)
    if len(asu_coords) == 0 or len(target_coords) == 0:
        return asu_coords, asu_radii, 0
    cell = st.cell
    sg = st.find_spacegroup()
    if sg is None or not cell.is_crystal():
        return asu_coords, asu_radii, 1

    pad = cutoff + 4.0
    t_min = target_coords.min(axis=0) - pad
    t_max = target_coords.max(axis=0) + pad

    corners_frac = []
    for cx in (t_min[0], t_max[0]):
        for cy in (t_min[1], t_max[1]):
            for cz in (t_min[2], t_max[2]):
                f = cell.fractionalize(gemmi.Position(cx, cy, cz))
                corners_frac.append([f.x, f.y, f.z])
    cf = np.asarray(corners_frac)
    f_lo = cf.min(axis=0)
    f_hi = cf.max(axis=0)

    asu_frac = np.empty_like(asu_coords)
    for i in range(len(asu_coords)):
        f = cell.fractionalize(gemmi.Position(asu_coords[i, 0], asu_coords[i, 1], asu_coords[i, 2]))
        asu_frac[i] = [f.x, f.y, f.z]

    orth = np.array(cell.orth.mat.tolist(), dtype=float)
    env_coords_list = []
    env_radii_list = []
    n_sym_images = 0

    for op in sg.operations():
        rot = np.array(op.rot, dtype=float) / op.DEN
        trn = np.array(op.tran, dtype=float) / op.DEN
        sym_f = asu_frac @ rot.T + trn
        sf_min = sym_f.min(axis=0)
        sf_max = sym_f.max(axis=0)

        u_lo = int(math.floor(f_lo[0] - sf_max[0]))
        u_hi = int(math.ceil(f_hi[0] - sf_min[0]))
        v_lo = int(math.floor(f_lo[1] - sf_max[1]))
        v_hi = int(math.ceil(f_hi[1] - sf_min[1]))
        w_lo = int(math.floor(f_lo[2] - sf_max[2]))
        w_hi = int(math.ceil(f_hi[2] - sf_min[2]))

        for du in range(u_lo, u_hi + 1):
            for dv in range(v_lo, v_hi + 1):
                for dw in range(w_lo, w_hi + 1):
                    shifted_f = sym_f + np.array([du, dv, dw], dtype=float)
                    cart = shifted_f @ orth.T
                    mask = (
                        (cart[:, 0] >= t_min[0]) & (cart[:, 0] <= t_max[0])
                        & (cart[:, 1] >= t_min[1]) & (cart[:, 1] <= t_max[1])
                        & (cart[:, 2] >= t_min[2]) & (cart[:, 2] <= t_max[2])
                    )
                    if mask.any():
                        n_sym_images += 1
                        env_coords_list.append(cart[mask])
                        env_radii_list.append(asu_radii[mask])

    if not env_coords_list:
        return asu_coords, asu_radii, n_sym_images
    return np.vstack(env_coords_list), np.concatenate(env_radii_list), n_sym_images


def compute_sasa_for_atoms(
    target_coords: np.ndarray,
    target_radii: np.ndarray,
    env_coords: np.ndarray,
    env_radii: np.ndarray,
) -> np.ndarray:
    n_t = len(target_coords)
    sasa = np.zeros(n_t, dtype=float)
    if n_t == 0:
        return sasa
    env_rp = env_radii + PROBE_RADIUS
    env_rp2 = env_rp * env_rp

    for i in range(n_t):
        ci = target_coords[i]
        ri = target_radii[i] + PROBE_RADIUS
        diff = env_coords - ci
        d2 = np.einsum("ij,ij->i", diff, diff)
        rmax = ri + env_rp
        nbr = (d2 > 1e-6) & (d2 < rmax * rmax)
        if not nbr.any():
            sasa[i] = 4.0 * math.pi * ri * ri
            continue
        nc = env_coords[nbr]
        nr2 = env_rp2[nbr]
        pts = ci + ri * UNIT_SPHERE
        dd = pts[:, None, :] - nc[None, :, :]
        dist2 = np.einsum("ijk,ijk->ij", dd, dd)
        occluded = (dist2 < nr2[None, :]).any(axis=1)
        exposed_frac = float((~occluded).mean())
        sasa[i] = exposed_frac * 4.0 * math.pi * ri * ri
    return sasa


def evaluate_exit_cone_6A(
    atom_pos: np.ndarray,
    lig_centroid: np.ndarray,
    protein_coords: np.ndarray,
    protein_radii: np.ndarray,
    linker_radius: float = 1.50,
) -> tuple[float, float]:
    """Check +6.0 A steric exit clearance DIRECTLY from `atom_pos` (never a neighbor!).
    Samples outward hemisphere rays (dot(ray, atom_pos - lig_centroid) > 0.15) at
    2.0, 3.5, 5.0, and 6.0 A from `atom_pos`, adding `linker_radius` (default 1.50 A;
    1.70 A sensitivity also exported) to each protein heavy-atom vdW radius.
    Returns (pct_clear_rays_6A, best_ray_min_protein_dist_A).
    """
    outward = atom_pos - lig_centroid
    norm = float(np.linalg.norm(outward))
    if norm < 1e-6 or len(protein_coords) == 0:
        return (100.0, 99.0)
    u_out = outward / norm
    rays = UNIT_SPHERE[(UNIT_SPHERE @ u_out) > 0.15]
    if len(rays) == 0:
        rays = u_out[None, :]

    # Filter nearby protein atoms within 10.5 A of atom_pos
    diff0 = protein_coords - atom_pos
    d0 = np.sqrt(np.einsum("ij,ij->i", diff0, diff0))
    near = d0 < 10.5
    if not near.any():
        return (100.0, 10.5)
    pc = protein_coords[near]
    pr = protein_radii[near] + linker_radius  # protein vdW + linker atom clearance envelope

    clear_count = 0
    best_min_dist = 0.0
    steps = (2.0, 3.5, 5.0, 6.0)
    for rvec in rays:
        ray_min_margin = 99.0
        clashed = False
        for t in steps:
            pt = atom_pos + t * rvec
            dd = pc - pt
            dist = np.sqrt(np.einsum("ij,ij->i", dd, dd))
            min_d = float(dist.min())
            if (dist < pr).any():
                clashed = True
            if min_d < ray_min_margin:
                ray_min_margin = min_d
        if not clashed:
            clear_count += 1
        if ray_min_margin > best_min_dist:
            best_min_dist = ray_min_margin
    return (round(100.0 * clear_count / len(rays), 1), round(best_min_dist, 2))


def find_ligand_residue(model: gemmi.Model, lig_chain: str, lig_ccd: str) -> tuple[gemmi.Residue | None, str]:
    # First check preferred chain
    for ch in model:
        if ch.name == lig_chain:
            for res in ch:
                if res.name.upper() == lig_ccd.upper():
                    return res, ch.name
    # Fallback: scan all chains in model (BioAssembly 1 may rename/select chain)
    for ch in model:
        for res in ch:
            if res.name.upper() == lig_ccd.upper():
                return res, ch.name
    return None, ""


def main() -> None:
    summary_rows: list[dict[str, Any]] = []
    exit_rows: list[dict[str, Any]] = []
    lys_rows: list[dict[str, Any]] = []

    for spec in STRUCTURES:
        pid = spec["pdb"]
        cif_path = PDB_DIR / f"{pid}.cif"
        if not cif_path.exists():
            raise FileNotFoundError(f"Missing mmCIF: {cif_path}")
        st = gemmi.read_structure(str(cif_path))
        st.setup_entities()
        asu_model = st[0]

        # Build Deposited Biological Assembly 1 (preserve canonical chain names cleanly)
        if st.assemblies:
            bio_model = gemmi.make_assembly(st.assemblies[0], asu_model, gemmi.HowToNameCopiedChain.Short)
        else:
            bio_model = asu_model

        bio_chains = [ch.name for ch in bio_model if any(r.entity_type == gemmi.EntityType.Polymer for r in ch)]
        t_chain = spec["target_chain"]

        # Locate target polymer chain in BioAssembly 1 (matching exact chain name first)
        target_ch_obj = next((ch for ch in bio_model if ch.name == t_chain and any(r.entity_type == gemmi.EntityType.Polymer for r in ch)), None)
        if target_ch_obj is None:
            target_ch_obj = next((ch for ch in bio_model if ch.name.startswith(t_chain) and any(r.entity_type == gemmi.EntityType.Polymer for r in ch)), None)
        if target_ch_obj is None and len(bio_model) > 0:
            target_ch_obj = bio_model[0]
        t_chain = target_ch_obj.name if target_ch_obj is not None else t_chain

        # Inspect target chain ordering at residue 61 and residue 95 (for RAS structures only)
        is_ras_struct = any(k in spec["group"] for k in ("NRAS", "RAS_ON", "KRAS"))
        r61_res = None
        r95_res = None
        if target_ch_obj is not None and is_ras_struct:
            for res in target_ch_obj:
                if res.entity_type == gemmi.EntityType.Polymer:
                    if res.seqid.num == 61:
                        r61_res = res
                    if res.seqid.num == 95:
                        r95_res = res

        # Collect BioAssembly 1 environment atoms (all polymer + non-solvent cofactors/ligands)
        bio_coords, bio_radii, n_zero_bio = collect_model_atoms(bio_model, allowed_chains=None, include_ligands=True)
        bio_prot_coords, bio_prot_radii, _ = collect_model_atoms(bio_model, allowed_chains=None, include_ligands=False)

        lig_ccd = spec["ligand"]
        lig_sasa_iso = np.nan
        lig_sasa_bio = np.nan
        lig_sasa_crys = np.nan
        n_lig_atoms = 0
        n_sym_imgs = 0
        min_dist_r95 = np.nan
        r95_closest_pair = ""
        min_dist_r95_sc = np.nan
        r95_closest_sc_pair = ""
        min_dist_r95_polar = np.nan
        r95_closest_polar_pair = ""
        min_dist_r61 = np.nan
        best_exit_atom = ""
        best_exit_sasa = np.nan
        n_surf_lys_30A = 0
        shoc2_interface_buried = np.nan
        k61_nz_sasa = np.nan

        # Check neo-Lys61 NZ SASA in Q61K structures (8VM2, 9BG3)
        if r61_res is not None and r61_res.name.upper() == "LYS":
            k61_atoms, _ = filter_primary_atoms(r61_res)
            nz = next((a for a in k61_atoms if a.name.strip() == "NZ"), None)
            if nz is not None:
                k61_nz_sasa = float(
                    compute_sasa_for_atoms(
                        np.array([[nz.pos.x, nz.pos.y, nz.pos.z]]),
                        np.array([atom_vdw("N")]),
                        bio_coords,
                        bio_radii,
                    )[0]
                )

        # For 9BTM (NRAS Q61R + SHOC2), compute NRAS interface area buried by SHOC2 in BioAssembly 1
        if pid == "9BTM":
            nras_iso_c, nras_iso_r, _ = collect_model_atoms(bio_model, allowed_chains={t_chain}, include_ligands=True)
            s_iso = float(compute_sasa_for_atoms(nras_iso_c, nras_iso_r, nras_iso_c, nras_iso_r).sum())
            s_bio = float(compute_sasa_for_atoms(nras_iso_c, nras_iso_r, bio_coords, bio_radii).sum())
            shoc2_interface_buried = round(s_iso - s_bio, 2)

        if lig_ccd:
            lig_res_bio, lig_ch_bio = find_ligand_residue(bio_model, spec["lig_chain"], lig_ccd)
            lig_res_asu, lig_ch_asu = find_ligand_residue(asu_model, spec["lig_chain"], lig_ccd)
            assert lig_res_bio is not None and lig_res_asu is not None, f"Ligand {lig_ccd} not found in {pid}"

            # Primary heavy atoms of ligand in BioAssembly 1 & ASU (for dynamic lattice)
            lig_atoms_bio, z_lig = filter_primary_atoms(lig_res_bio)
            lig_atoms_asu, _ = filter_primary_atoms(lig_res_asu)
            n_lig_atoms = len(lig_atoms_bio)
            lc_bio = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig_atoms_bio], dtype=float)
            lr_bio = np.array([atom_vdw(a.element.name) for a in lig_atoms_bio], dtype=float)
            lc_asu = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig_atoms_asu], dtype=float)
            lr_asu = np.array([atom_vdw(a.element.name) for a in lig_atoms_asu], dtype=float)
            lig_centroid = lc_bio.mean(axis=0)

            # Isolated chain environment = target polymer chain (+ ligand itself, excluding partner chains like CypA/BRAF/KSR1!)
            iso_chains = {t_chain}
            if lig_ch_bio == t_chain:
                iso_coords, iso_radii, _ = collect_model_atoms(bio_model, allowed_chains=iso_chains, include_ligands=True)
            else:
                # For CypA tri-complexes (ligand stored on CypA chain C), isolated NRAS + ligand excludes CypA polymer!
                t_c, t_r, _ = collect_model_atoms(bio_model, allowed_chains={t_chain}, include_ligands=True)
                iso_coords = np.vstack([t_c, lc_bio])
                iso_radii = np.concatenate([t_r, lr_bio])

            # Dynamic 14 A crystal lattice environment around ASU ligand
            crys_coords, crys_radii, n_sym_imgs = build_dynamic_crystal_env(st, lc_asu, cutoff=CRYSTAL_CUTOFF)

            sasa_iso_arr = compute_sasa_for_atoms(lc_bio, lr_bio, iso_coords, iso_radii)
            sasa_bio_arr = compute_sasa_for_atoms(lc_bio, lr_bio, bio_coords, bio_radii)
            sasa_crys_arr = compute_sasa_for_atoms(lc_asu, lr_asu, crys_coords, crys_radii)
            # Align crystal SASA by atom name to bio atoms
            crys_by_name = {a.name.strip(): float(sv) for a, sv in zip(lig_atoms_asu, sasa_crys_arr)}

            lig_sasa_iso = round(float(sasa_iso_arr.sum()), 2)
            lig_sasa_bio = round(float(sasa_bio_arr.sum()), 2)
            lig_sasa_crys = round(float(sasa_crys_arr.sum()), 2)

            # Distance from ligand to residue 95 (all heavy-atom, side-chain, and strict N/O polar contacts)
            if r95_res is not None:
                a95, _ = filter_primary_atoms(r95_res)
                if a95:
                    all_pairs = []
                    sc_pairs = []
                    polar_pairs = []
                    for la in lig_atoms_bio:
                        for ra in a95:
                            d = float(la.pos.dist(ra.pos))
                            lbl = f"{la.name.strip()}-{ra.name.strip()}"
                            all_pairs.append((d, lbl))
                            if ra.name.strip() not in ("N", "CA", "C", "O", "OXT"):
                                sc_pairs.append((d, lbl))
                            if la.element.name in ("N", "O") and ra.element.name in ("N", "O"):
                                polar_pairs.append((d, lbl))
                    all_pairs.sort()
                    min_dist_r95 = round(all_pairs[0][0], 2)
                    r95_closest_pair = all_pairs[0][1]
                    if sc_pairs:
                        sc_pairs.sort()
                        min_dist_r95_sc = round(sc_pairs[0][0], 2)
                        r95_closest_sc_pair = sc_pairs[0][1]
                    if polar_pairs:
                        polar_pairs.sort()
                        min_dist_r95_polar = round(polar_pairs[0][0], 2)
                        r95_closest_polar_pair = polar_pairs[0][1]
            if r61_res is not None:
                a61, _ = filter_primary_atoms(r61_res)
                if a61:
                    c61 = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in a61])
                    min_dist_r61 = round(float(np.sqrt(((lc_bio[:, None, :] - c61[None, :, :]) ** 2).sum(axis=2)).min()), 2)

            # Enumerate strict occ > 0.0 resolved-NZ surface lysines on target_chain within 30 A of ligand centroid
            surf_lys_positions: list[tuple[str, int, np.ndarray, float]] = []
            if target_ch_obj is not None:
                for res in target_ch_obj:
                    if res.entity_type != gemmi.EntityType.Polymer or res.name.upper() != "LYS":
                        continue
                    latoms, zc_k = filter_primary_atoms(res)
                    nz_atom = next((a for a in latoms if a.name.strip() == "NZ"), None)
                    if nz_atom is None:
                        continue  # strictly require resolved occ > 0.0 NZ!
                    nz_pos = np.array([nz_atom.pos.x, nz_atom.pos.y, nz_atom.pos.z], dtype=float)
                    dist_lig = float(np.sqrt(((lc_bio - nz_pos) ** 2).sum(axis=1)).min())
                    if dist_lig > 30.0:
                        continue
                    # Side-chain atoms (exclude backbone N, CA, C, O)
                    sc_atoms = [a for a in latoms if a.name.strip() not in ("N", "CA", "C", "O", "OXT")]
                    sc_c = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in sc_atoms], dtype=float)
                    sc_r = np.array([atom_vdw(a.element.name) for a in sc_atoms], dtype=float)
                    sc_sasa = float(compute_sasa_for_atoms(sc_c, sc_r, bio_coords, bio_radii).sum())
                    nz_sasa = float(compute_sasa_for_atoms(nz_pos[None, :], np.array([atom_vdw("N")]), bio_coords, bio_radii)[0])
                    is_surf = sc_sasa >= 40.0
                    if is_surf:
                        surf_lys_positions.append((t_chain, int(res.seqid.num), nz_pos, sc_sasa))
                    lys_rows.append(
                        {
                            "pdb": pid,
                            "group": spec["group"],
                            "ligand": lig_ccd,
                            "chain": t_chain,
                            "res_num": int(res.seqid.num),
                            "residue_label": f"K{int(res.seqid.num)}",
                            "nz_occ": round(float(nz_atom.occ), 2),
                            "min_dist_to_ligand_A": round(dist_lig, 2),
                            "sc_sasa_bioasm1_A2": round(sc_sasa, 2),
                            "nz_sasa_bioasm1_A2": round(nz_sasa, 2),
                            "is_surface_ge40A2": is_surf,
                            "is_neo_q61k": bool(int(res.seqid.num) == 61 and "Q61K" in spec["engineered_muts"]),
                        }
                    )
            n_surf_lys_30A = len(surf_lys_positions)

            # Export top 10 solvent-exposed ligand atoms (BioAssembly 1) with direct +6.0 A steric clearance
            order_atoms = np.argsort(-sasa_bio_arr)
            for rank_i, aidx in enumerate(order_atoms[:10], 1):
                a_obj = lig_atoms_bio[int(aidx)]
                aname = a_obj.name.strip()
                apos = lc_bio[int(aidx)]
                pct_clr, best_min_d = evaluate_exit_cone_6A(apos, lig_centroid, bio_prot_coords, bio_prot_radii, linker_radius=1.50)
                pct_clr_170, _ = evaluate_exit_cone_6A(apos, lig_centroid, bio_prot_coords, bio_prot_radii, linker_radius=1.70)
                # Nearest resolved-NZ surface lysine distance directly from THIS exit atom
                if surf_lys_positions:
                    kdists = [(float(np.linalg.norm(apos - kp)), f"K{knum}") for _, knum, kp, _ in surf_lys_positions]
                    kdists.sort(key=lambda x: x[0])
                    near_k_dist, near_k_lbl = round(kdists[0][0], 2), kdists[0][1]
                    n_k_within_20 = sum(1 for d, _ in kdists if d <= 20.0)
                else:
                    near_k_dist, near_k_lbl, n_k_within_20 = np.nan, "", 0

                if rank_i == 1:
                    best_exit_atom = f"{lig_ccd}:{aname}"
                    best_exit_sasa = round(float(sasa_bio_arr[int(aidx)]), 2)

                exit_rows.append(
                    {
                        "pdb": pid,
                        "group": spec["group"],
                        "ligand_ccd": lig_ccd,
                        "rank_bioasm1": rank_i,
                        "atom_name": aname,
                        "element": a_obj.element.name,
                        "sasa_iso_A2": round(float(sasa_iso_arr[int(aidx)]), 2),
                        "sasa_bioasm1_A2": round(float(sasa_bio_arr[int(aidx)]), 2),
                        "sasa_crystal14A_A2": round(crys_by_name.get(aname, np.nan), 2),
                        "delta_bio_minus_crys_A2": round(float(sasa_bio_arr[int(aidx)]) - crys_by_name.get(aname, np.nan), 2),
                        "exit_cone_6A_clear_pct": pct_clr,
                        "exit_cone_6A_clear_170A_sens_pct": pct_clr_170,
                        "exit_cone_6A_best_clearance_A": best_min_d,
                        "nearest_surface_lys": near_k_lbl,
                        "nearest_surface_lys_dist_A": near_k_dist,
                        "n_surface_lys_within_20A": n_k_within_20,
                    }
                )

        summary_rows.append(
            {
                "pdb": pid,
                "group": spec["group"],
                "resolution_A": round(float(st.resolution), 2),
                "spacegroup": st.spacegroup_hm,
                "target_chain": t_chain,
                "bioasm1_chains": "+".join(bio_chains),
                "engineered_muts": spec["engineered_muts"],
                "r61_resolved": (r61_res.name if r61_res is not None else "DISORDERED") if is_ras_struct else "N/A",
                "r95_identity": (r95_res.name if r95_res is not None else "N/A") if is_ras_struct else "N/A",
                "ligand_ccd": lig_ccd or "None",
                "n_lig_heavy_atoms": n_lig_atoms,
                "n_zero_occ_atoms_excluded": n_zero_bio,
                "lig_sasa_iso_A2": lig_sasa_iso,
                "lig_sasa_bioasm1_A2": lig_sasa_bio,
                "lig_sasa_crystal14A_A2": lig_sasa_crys,
                "delta_iso_to_bio_A2": round(lig_sasa_iso - lig_sasa_bio, 2) if pd.notna(lig_sasa_iso) else np.nan,
                "delta_bio_to_crys_A2": round(lig_sasa_bio - lig_sasa_crys, 2) if pd.notna(lig_sasa_bio) else np.nan,
                "n_crystal_sym_images_14A": n_sym_imgs,
                "min_dist_lig_to_r95_A": min_dist_r95,
                "r95_closest_atom_pair": r95_closest_pair,
                "min_dist_lig_to_r95_sc_A": min_dist_r95_sc,
                "r95_closest_sc_pair": r95_closest_sc_pair,
                "min_dist_lig_to_r95_polar_A": min_dist_r95_polar,
                "r95_closest_polar_pair": r95_closest_polar_pair,
                "min_dist_lig_to_r61_A": min_dist_r61,
                "top_exit_atom": best_exit_atom,
                "top_exit_atom_bioasm1_sasa_A2": best_exit_sasa,
                "n_resolved_nz_surface_lys_30A": n_surf_lys_30A,
                "k61_nz_sasa_A2": round(k61_nz_sasa, 2) if pd.notna(k61_nz_sasa) else np.nan,
                "shoc2_interface_buried_A2": shoc2_interface_buried,
                "note": spec["note"],
            }
        )

    sum_df = pd.DataFrame(summary_rows)
    ex_df = pd.DataFrame(exit_rows)
    lys_df = pd.DataFrame(lys_rows)
    sum_df.to_csv(BASE_DIR / "nras_pdb_sasa_summary.csv", index=False)
    ex_df.to_csv(BASE_DIR / "nras_pdb_exit_vectors.csv", index=False)
    lys_df.to_csv(BASE_DIR / "nras_pdb_lysines.csv", index=False)
    print(f"Wrote nras_pdb_sasa_summary.csv ({len(sum_df)} structures)")
    print(f"Wrote nras_pdb_exit_vectors.csv ({len(ex_df)} ligand atoms)")
    print(f"Wrote nras_pdb_lysines.csv ({len(lys_df)} resolved-NZ lysine records)")
    print("\n=== PILLAR 4 SASA & LEU95/HIS95 SUMMARY ===")
    print(
        sum_df[
            [
                "pdb", "resolution_A", "r61_resolved", "r95_identity", "ligand_ccd",
                "lig_sasa_iso_A2", "lig_sasa_bioasm1_A2", "lig_sasa_crystal14A_A2",
                "min_dist_lig_to_r95_A", "top_exit_atom", "top_exit_atom_bioasm1_sasa_A2",
                "n_resolved_nz_surface_lys_30A",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
