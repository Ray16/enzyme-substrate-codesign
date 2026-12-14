"""Enzyme active-site 3D pharmacophore extraction (protein + cofactors + metals)
and bidirectional Enzyme-Ligand Modality Matching.

Designed to sit symmetrically alongside `codesign/pharmacophore.py`:
  - Extracts typed 3D pharmacophore nodes (`Donor`, `Acceptor`, `PosIonizable`,
    `NegIonizable`, `Hydrophobe`, `Aromatic`, `Metal`) from the active-site shell
    around the catalytic center and bound ligand across ALL oligomeric chains.
  - Treats cofactors (`NAD`, `NAI`, `NDP`, `FAD`, `FMN`, `PLP`, `LLP`) as
    first-class pharmacophore contributors via RDKit `BaseFeatures.fdef`
    (with canonical CCD SMILES identification for Boltz-2 PDB `LIG` chains).
  - Computes directional vectors for every node: H-bond bond->atom vectors,
    aromatic ring plane normals (SVD), and metal open-coordination vectors.
  - Classifies mutability into 3 enzymology tiers (`IMMUTABLE_CATALYTIC`,
    `IMMUTABLE_BACKBONE`, `DESIGNABLE_SIDECHAIN`), flags cross-chain interface
    residues, computes burial depth, and indexes all nodes by radial zone
    (`Zone1`..`Zone4`) from the catalytic center.
  - Provides parallel batch execution (`ProcessPoolExecutor`) with zero accuracy
    compromises.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
import os
from pathlib import Path
from typing import Any, Sequence

import gemmi
import numpy as np
from rdkit import Chem

from .pharmacophore import (
    COMPLEMENTARY_TYPES,
    INTERACTION_CUTOFFS,
    PROTEIN_ACCEPTOR_ATOMS,
    PROTEIN_AROMATIC_RESIDUES,
    PROTEIN_DONOR_ATOMS,
    PROTEIN_HYDROPHOBE_RESIDUES,
    PROTEIN_NEG_ATOMS,
    PROTEIN_POS_ATOMS,
    PharmacophoreFeature,
    PosePharmacophoreProfile,
    _build_ligand_rdkit_mol,
    _parse_complex,
    extract_ligand_pharmacophore,
    profile_pose_pharmacophore,
)


# ---------------------------------------------------------------------------
# Canonical cofactor SMILES library (for exact RDKit pharmacophore extraction)
# ---------------------------------------------------------------------------

COFACTOR_SMILES: dict[str, str] = {
    "NAD": "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)c1",
    "NAI": "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1",
    "NDP": "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1",
    "NAP": "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)([O-])[O-])[C@@H]3O)[C@@H](O)[C@H]2O)c1",
    "FAD": "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)c2cc1C",
    "FMN": "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)COP(=O)([O-])[O-])c2cc1C",
    "PLP": "Cc1ncc(COP(=O)([O-])[O-])c(C=O)c1[O-]",
    # Protein-bound LLP residue (peptide-bonded, 24 heavy atoms without OXT)
    "LLP": "Cc1ncc(COP(=O)([O-])[O-])c(C=NCCCCC(N)C=O)c1[O-]",
}

# Precomputed heavy-atom count & element signature for Boltz-2 PDB `LIG` cofactor identification
_COFACTOR_SIGNATURES: dict[str, tuple[int, int, int]] = {}
for _ck, _csmi in COFACTOR_SMILES.items():
    _cm = Chem.MolFromSmiles(_csmi)
    if _cm is not None:
        _elems = [a.GetSymbol() for a in _cm.GetAtoms()]
        _COFACTOR_SIGNATURES[_ck] = (len(_elems), _elems.count("P"), _elems.count("N"))

METAL_RESNAMES = {"ZN", "MG", "MN", "FE", "CU"}

# Aromatic ring atom names for protein sidechain ring-normal calculation
AROMATIC_RING_ATOMS: dict[str, set[str]] = {
    "PHE": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TYR": {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "TRP": {"CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "HIS": {"CG", "ND1", "CD2", "CE1", "NE2"},
}

# Heavy-atom parent lookup for sidechain polar bond->atom direction vectors
POLAR_PARENT_ATOM: dict[tuple[str, str], str] = {
    ("SER", "OG"): "CB",
    ("THR", "OG1"): "CB",
    ("TYR", "OH"): "CZ",
    ("ASN", "OD1"): "CG",
    ("ASN", "ND2"): "CG",
    ("GLN", "OE1"): "CD",
    ("GLN", "NE2"): "CD",
    ("ASP", "OD1"): "CG",
    ("ASP", "OD2"): "CG",
    ("GLU", "OE1"): "CD",
    ("GLU", "OE2"): "CD",
    ("LYS", "NZ"): "CE",
    ("ARG", "NE"): "CD",
    ("ARG", "NH1"): "CZ",
    ("ARG", "NH2"): "CZ",
    ("TRP", "NE1"): "CD1",
    ("HIS", "ND1"): "CG",
    ("HIS", "NE2"): "CD2",
}


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------

@dataclass
class PocketPharmacophoreNode:
    """Single typed 3D pharmacophore feature in an enzyme active site."""

    node_id: str
    family: str  # Donor, Acceptor, PosIonizable, NegIonizable, Hydrophobe, Aromatic, Metal
    source: str  # sidechain | backbone | cofactor | metal
    mutability: str  # IMMUTABLE_CATALYTIC | IMMUTABLE_BACKBONE | DESIGNABLE_SIDECHAIN
    chain: str
    resnum: int
    resname: str
    atom_names: tuple[str, ...]
    coords: tuple[float, float, float]
    direction: tuple[float, float, float] | None = None
    r_cat_A: float = 0.0
    zone: str = "Zone1"  # Zone1 (0-5A), Zone2 (5-9A), Zone3 (9-16A), Zone4 (>16A)
    burial_index: float = 0.5
    is_interface: bool = False


@dataclass
class ActiveSitePharmacophore:
    """Complete active-site pharmacophore extracted from a co-folded holo complex."""

    structure_path: str
    catalytic_center: tuple[float, float, float]
    cofactor_names: list[str]
    metal_names: list[str]
    nodes: list[PocketPharmacophoreNode]
    n_sidechain_nodes: int
    n_backbone_nodes: int
    n_cofactor_nodes: int
    n_metal_nodes: int
    n_interface_nodes: int
    cofactor_template_matched: dict[str, bool] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class ModalityMatchResult:
    """Bidirectional Enzyme-Pharmacophore <-> Ligand-Pharmacophore match report."""

    structure_path: str
    nac_cf: float | None
    nac_raw: float | None
    buried_ligand_match_rate: float
    all_ligand_match_rate: float
    directional_hbond_match_rate: float
    zone12_trap_score: float
    matched_by_source: dict[str, int]  # sidechain, backbone, cofactor, metal
    unmatched_buried_features: list[str]
    zone12_traps: list[str]
    zone_histogram_enz: dict[str, dict[str, int]]
    zone_histogram_lig: dict[str, dict[str, int]]
    enzyme_node_counts: dict[str, int]
    ligand_extraction_valid: bool

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def _unit_vec(v: np.ndarray) -> tuple[float, float, float] | None:
    n = float(np.linalg.norm(v))
    if n < 1e-6:
        return None
    u = v / n
    return (round(float(u[0]), 4), round(float(u[1]), 4), round(float(u[2]), 4))


def _ring_normal(pts: np.ndarray) -> tuple[float, float, float] | None:
    if len(pts) < 3:
        return None
    centered = pts - pts.mean(axis=0)
    try:
        _, _, vh = np.linalg.svd(centered)
        return _unit_vec(vh[-1])
    except Exception:
        return None


def _radial_zone(r_cat: float) -> str:
    if r_cat <= 5.0:
        return "Zone1"
    if r_cat <= 9.0:
        return "Zone2"
    if r_cat <= 16.0:
        return "Zone3"
    return "Zone4"


def _compute_burial_index(pt: np.ndarray, all_env_coords: np.ndarray, radius: float = 8.0) -> float:
    """Fast heavy-atom contact density within 8.0 A normalized to [0, 1]."""
    if len(all_env_coords) == 0:
        return 0.0
    cnt = int((np.linalg.norm(all_env_coords - pt[None, :], axis=-1) <= radius).sum())
    return round(min(1.0, cnt / 90.0), 3)


def _identify_cofactor_name(resname: str, atoms: list[tuple[str, str, np.ndarray]]) -> str | None:
    rn = resname.upper()
    if rn in COFACTOR_SMILES:
        return rn
    # Identify Boltz-2 PDB `LIG` cofactor chains by (n_heavy, n_P, n_N) signature
    n = len(atoms)
    elems = [a[1].upper() for a in atoms]
    sig = (n, elems.count("P"), elems.count("N"))
    # Prefer reduced NAI/NDP over NAD/NAP when signature matches identically
    for preferred in ("NAI", "NDP", "FAD", "FMN", "PLP", "LLP", "NAD", "NAP"):
        if _COFACTOR_SIGNATURES.get(preferred) == sig:
            return preferred
    return None


def _extract_cofactor_nodes(
    chain: str,
    resnum: int,
    resname: str,
    atoms: list[tuple[str, str, np.ndarray]],
    cat_center: np.ndarray,
    all_env_coords: np.ndarray,
) -> tuple[list[PocketPharmacophoreNode], str, bool]:
    """Extract typed 3D pharmacophore nodes from a cofactor using RDKit BaseFeatures."""
    cof_key = _identify_cofactor_name(resname, atoms)
    tmpl_smi = COFACTOR_SMILES.get(cof_key) if cof_key else None
    mol, matched = _build_ligand_rdkit_mol(atoms, template_smiles=tmpl_smi)
    feats = extract_ligand_pharmacophore(mol)
    conf = mol.GetConformer()

    nodes: list[PocketPharmacophoreNode] = []
    for idx, f in enumerate(feats):
        xyz = np.array(f.coords, dtype=float)
        r_cat = float(np.linalg.norm(xyz - cat_center))
        # Compute aromatic ring normal for cofactor aromatic rings (nicotinamide, isoalloxazine, pyridinium)
        direction = f.direction
        if f.family == "Aromatic" and len(f.atom_indices) >= 5:
            rpts = np.array([list(conf.GetAtomPosition(ai)) for ai in f.atom_indices], dtype=float)
            direction = _ring_normal(rpts)
        anames = tuple(atoms[ai][0] for ai in f.atom_indices if ai < len(atoms))
        nodes.append(
            PocketPharmacophoreNode(
                node_id=f"cof:{chain}:{cof_key or resname}{resnum}:{f.family}:{idx}",
                family=f.family,
                source="cofactor",
                mutability="IMMUTABLE_CATALYTIC",
                chain=chain,
                resnum=resnum,
                resname=cof_key or resname,
                atom_names=anames,
                coords=f.coords,
                direction=direction,
                r_cat_A=round(r_cat, 3),
                zone=_radial_zone(r_cat),
                burial_index=_compute_burial_index(xyz, all_env_coords),
                is_interface=False,
            )
        )
    return nodes, (cof_key or resname), matched


# ---------------------------------------------------------------------------
# Core Enzyme Active-Site Pharmacophore Extractor
# ---------------------------------------------------------------------------

def extract_pocket_pharmacophore(
    structure_path: str | Path,
    *,
    ligand_chain: str | None = None,
    pocket_radius_A: float = 6.5,
    locked_positions: Sequence[int] = (),
) -> ActiveSitePharmacophore:
    """Extract a complete, typed 3D Enzyme Active-Site Pharmacophore (protein + cofactors + metals)."""
    st = gemmi.read_structure(str(structure_path))
    model = st[0]
    locked_set = set(locked_positions)

    # First pass: locate ligand, cofactors, metals, and all protein residues
    chosen_chain, lig_atoms, _prot_flat, _cof_flat = _parse_complex(structure_path, ligand_chain=ligand_chain)
    lig_coords = np.array([x[2] for x in lig_atoms], dtype=float)

    prot_residues: list[dict[str, Any]] = []
    cof_entities: list[tuple[str, int, str, list[tuple[str, str, np.ndarray]]]] = []
    metal_entities: list[tuple[str, int, str, str, np.ndarray]] = []
    all_env_pts: list[np.ndarray] = []
    chain_coords: dict[str, list[np.ndarray]] = {}

    for ch in model:
        cn = ch.name.strip()
        for res in ch:
            rn = res.name.strip()
            rnum = res.seqid.num
            if cn == chosen_chain:
                continue
            is_aa = gemmi.find_tabulated_residue(rn).is_amino_acid() and rn != "LLP"
            if is_aa:
                amap: dict[str, tuple[str, np.ndarray]] = {}
                rpts = []
                for a in res:
                    if a.element.name == "H":
                        continue
                    pt = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                    amap[a.name.strip()] = (a.element.name, pt)
                    rpts.append(pt)
                    all_env_pts.append(pt)
                    chain_coords.setdefault(cn, []).append(pt)
                if rpts:
                    prot_residues.append({"chain": cn, "resnum": rnum, "resname": rn, "atoms": amap, "pts": np.array(rpts)})
            elif rn in METAL_RESNAMES or (len(res) == 1 and next(iter(res)).element.name.upper() in METAL_RESNAMES):
                for a in res:
                    el = a.element.name.upper()
                    pt = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                    metal_entities.append((cn, rnum, el if el in METAL_RESNAMES else rn, a.name.strip(), pt))
                    all_env_pts.append(pt)
            elif rn in ("LLP", "PLP", "FAD", "FMN", "NAD", "NAI", "NDP", "NAP") or (cn in ("C", "D") and rn == "LIG"):
                atoms = [
                    (a.name.strip(), a.element.name, np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float))
                    for a in res
                    if a.element.name != "H"
                ]
                if atoms:
                    cof_entities.append((cn, rnum, rn, atoms))
                    for _, _, pt in atoms:
                        all_env_pts.append(pt)

    all_env_coords = np.array(all_env_pts, dtype=float) if all_env_pts else np.zeros((0, 3))
    chain_arrays = {cn: np.array(pts, dtype=float) for cn, pts in chain_coords.items()}

    # Determine active catalytic center (closest cofactor reactive atom or metal to ligand)
    cat_candidates: list[np.ndarray] = []
    for _cn, _rn, _rname, atoms in cof_entities:
        for aname, _el, pt in atoms:
            if aname in ("C4N", "C4", "N5", "C4A", "C4'"):
                cat_candidates.append(pt)
    for _cn, _rn, _rname, _an, pt in metal_entities:
        cat_candidates.append(pt)
    if cat_candidates:
        cat_center = min(cat_candidates, key=lambda c: float(np.linalg.norm(lig_coords - c[None, :], axis=-1).min()))
    else:
        cat_center = lig_coords.mean(axis=0)

    # Identify metal-coordinating residues (within 2.65 A of any pocket metal) -> IMMUTABLE_CATALYTIC
    metal_coord_res: set[tuple[str, int]] = set()
    nodes: list[PocketPharmacophoreNode] = []
    metal_names: list[str] = []

    for cn, rnum, rn, an, mpt in metal_entities:
        d_to_lig = float(np.linalg.norm(lig_coords - mpt[None, :], axis=-1).min())
        d_to_cat = float(np.linalg.norm(mpt - cat_center))
        if d_to_lig > pocket_radius_A + 4.0 and d_to_cat > 8.0:
            continue
        metal_names.append(rn)
        # Find coordinating protein atoms <= 2.65 A to compute open-coordination vector
        coord_vecs = []
        for pr in prot_residues:
            d_m = np.linalg.norm(pr["pts"] - mpt[None, :], axis=-1)
            if d_m.min() <= 2.65:
                metal_coord_res.add((pr["chain"], pr["resnum"]))
                for _an, (_el, apt) in pr["atoms"].items():
                    if float(np.linalg.norm(apt - mpt)) <= 2.65:
                        coord_vecs.append(apt - mpt)
        open_dir = _unit_vec(-np.mean(coord_vecs, axis=0)) if coord_vecs else None
        r_cat = float(np.linalg.norm(mpt - cat_center))
        nodes.append(
            PocketPharmacophoreNode(
                node_id=f"metal:{cn}:{rn}{rnum}",
                family="Metal",
                source="metal",
                mutability="IMMUTABLE_CATALYTIC",
                chain=cn,
                resnum=rnum,
                resname=rn,
                atom_names=(an,),
                coords=(round(float(mpt[0]), 3), round(float(mpt[1]), 3), round(float(mpt[2]), 3)),
                direction=open_dir,
                r_cat_A=round(r_cat, 3),
                zone=_radial_zone(r_cat),
                burial_index=_compute_burial_index(mpt, all_env_coords),
                is_interface=False,
            )
        )

    # Extract cofactor pharmacophores (only cofactors belonging to the active pocket, <= 12 A of ligand/cat_center)
    cof_names: list[str] = []
    cof_matched: dict[str, bool] = {}
    for cn, rnum, rn, atoms in cof_entities:
        cpts = np.array([a[2] for a in atoms], dtype=float)
        d_lig = float(np.linalg.norm(cpts[:, None, :] - lig_coords[None, :, :], axis=-1).min())
        d_cat = float(np.linalg.norm(cpts - cat_center[None, :], axis=-1).min())
        if d_lig > pocket_radius_A + 5.5 and d_cat > 10.0:
            continue
        cnodes, ckey, is_m = _extract_cofactor_nodes(cn, rnum, rn, atoms, cat_center, all_env_coords)
        # Keep cofactor features within active-site shell (<= pocket_radius + 4 A of ligand or <= 8 A of cat_center)
        for nd in cnodes:
            npt = np.array(nd.coords, dtype=float)
            if float(np.linalg.norm(lig_coords - npt[None, :], axis=-1).min()) <= pocket_radius_A + 2.5 or nd.r_cat_A <= 8.0:
                nodes.append(nd)
        cof_names.append(ckey)
        cof_matched[f"{cn}:{ckey}{rnum}"] = is_m

    # Extract protein active-site pocket nodes across ALL chains
    for pr in prot_residues:
        cn, rnum, rn, amap, rpts = pr["chain"], pr["resnum"], pr["resname"], pr["atoms"], pr["pts"]
        d_lig = float(np.linalg.norm(rpts[:, None, :] - lig_coords[None, :, :], axis=-1).min())
        d_cat = float(np.linalg.norm(rpts - cat_center[None, :], axis=-1).min())
        if d_lig > pocket_radius_A and d_cat > 6.5:
            continue

        # Cross-chain oligomeric interface check (<= 4.5 A to another protein chain)
        is_iface = False
        for ocn, opts in chain_arrays.items():
            if ocn == cn:
                continue
            if float(np.linalg.norm(rpts[:, None, :] - opts[None, :, :], axis=-1).min()) <= 4.5:
                is_iface = True
                break

        sc_mut = "IMMUTABLE_CATALYTIC" if ((cn, rnum) in metal_coord_res or rnum in locked_set) else "DESIGNABLE_SIDECHAIN"

        # 1. Backbone Donor (N) and Acceptor (O)
        if "N" in amap and "CA" in amap:
            npt = amap["N"][1]
            if float(np.linalg.norm(lig_coords - npt[None, :], axis=-1).min()) <= pocket_radius_A:
                rc = float(np.linalg.norm(npt - cat_center))
                nodes.append(
                    PocketPharmacophoreNode(
                        node_id=f"bb:{cn}:{rn}{rnum}:Donor:N",
                        family="Donor", source="backbone", mutability="IMMUTABLE_BACKBONE",
                        chain=cn, resnum=rnum, resname=rn, atom_names=("N",),
                        coords=(round(float(npt[0]), 3), round(float(npt[1]), 3), round(float(npt[2]), 3)),
                        direction=_unit_vec(npt - amap["CA"][1]),
                        r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                        burial_index=_compute_burial_index(npt, all_env_coords),
                        is_interface=is_iface,
                    )
                )
        if "O" in amap and "C" in amap:
            opt = amap["O"][1]
            if float(np.linalg.norm(lig_coords - opt[None, :], axis=-1).min()) <= pocket_radius_A:
                rc = float(np.linalg.norm(opt - cat_center))
                nodes.append(
                    PocketPharmacophoreNode(
                        node_id=f"bb:{cn}:{rn}{rnum}:Acceptor:O",
                        family="Acceptor", source="backbone", mutability="IMMUTABLE_BACKBONE",
                        chain=cn, resnum=rnum, resname=rn, atom_names=("O",),
                        coords=(round(float(opt[0]), 3), round(float(opt[1]), 3), round(float(opt[2]), 3)),
                        direction=_unit_vec(opt - amap["C"][1]),
                        r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                        burial_index=_compute_burial_index(opt, all_env_coords),
                        is_interface=is_iface,
                    )
                )

        # 2. Sidechain Polar & Charged atoms
        for an, (_el, apt) in amap.items():
            if an in ("N", "CA", "C", "O"):
                continue
            parent_an = POLAR_PARENT_ATOM.get((rn, an))
            pdir = _unit_vec(apt - amap[parent_an][1]) if (parent_an and parent_an in amap) else None
            rc = float(np.linalg.norm(apt - cat_center))
            b_idx = _compute_burial_index(apt, all_env_coords)
            c_tup = (round(float(apt[0]), 3), round(float(apt[1]), 3), round(float(apt[2]), 3))

            if an in PROTEIN_DONOR_ATOMS.get(rn, ()):
                nodes.append(PocketPharmacophoreNode(
                    node_id=f"sc:{cn}:{rn}{rnum}:Donor:{an}", family="Donor", source="sidechain",
                    mutability=sc_mut, chain=cn, resnum=rnum, resname=rn, atom_names=(an,),
                    coords=c_tup, direction=pdir, r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                    burial_index=b_idx, is_interface=is_iface,
                ))
            if an in PROTEIN_ACCEPTOR_ATOMS.get(rn, ()):
                nodes.append(PocketPharmacophoreNode(
                    node_id=f"sc:{cn}:{rn}{rnum}:Acceptor:{an}", family="Acceptor", source="sidechain",
                    mutability=sc_mut, chain=cn, resnum=rnum, resname=rn, atom_names=(an,),
                    coords=c_tup, direction=pdir, r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                    burial_index=b_idx, is_interface=is_iface,
                ))
            if an in PROTEIN_POS_ATOMS.get(rn, ()) and an in ("CZ", "NZ", "NE2"):
                nodes.append(PocketPharmacophoreNode(
                    node_id=f"sc:{cn}:{rn}{rnum}:PosIonizable:{an}", family="PosIonizable", source="sidechain",
                    mutability=sc_mut, chain=cn, resnum=rnum, resname=rn, atom_names=(an,),
                    coords=c_tup, direction=pdir, r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                    burial_index=b_idx, is_interface=is_iface,
                ))
            if an in PROTEIN_NEG_ATOMS.get(rn, ()) and an in ("CG", "CD"):
                nodes.append(PocketPharmacophoreNode(
                    node_id=f"sc:{cn}:{rn}{rnum}:NegIonizable:{an}", family="NegIonizable", source="sidechain",
                    mutability=sc_mut, chain=cn, resnum=rnum, resname=rn, atom_names=(an,),
                    coords=c_tup, direction=pdir, r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                    burial_index=b_idx, is_interface=is_iface,
                ))

        # 3. Sidechain Hydrophobe centroid
        if rn in PROTEIN_HYDROPHOBE_RESIDUES:
            h_atoms = [(an, apt) for an, (el, apt) in amap.items() if el == "C" and an not in ("C", "CA")]
            if h_atoms:
                h_cent = np.mean([x[1] for x in h_atoms], axis=0)
                rc = float(np.linalg.norm(h_cent - cat_center))
                nodes.append(PocketPharmacophoreNode(
                    node_id=f"sc:{cn}:{rn}{rnum}:Hydrophobe", family="Hydrophobe", source="sidechain",
                    mutability=sc_mut, chain=cn, resnum=rnum, resname=rn,
                    atom_names=tuple(x[0] for x in h_atoms),
                    coords=(round(float(h_cent[0]), 3), round(float(h_cent[1]), 3), round(float(h_cent[2]), 3)),
                    direction=_unit_vec(h_cent - amap["CA"][1]) if "CA" in amap else None,
                    r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                    burial_index=_compute_burial_index(h_cent, all_env_coords),
                    is_interface=is_iface,
                ))

        # 4. Sidechain Aromatic ring centroid + plane normal
        if rn in PROTEIN_AROMATIC_RESIDUES:
            r_atoms = [(an, amap[an][1]) for an in AROMATIC_RING_ATOMS.get(rn, ()) if an in amap]
            if len(r_atoms) >= 5:
                ring_pts = np.array([x[1] for x in r_atoms], dtype=float)
                ring_cent = ring_pts.mean(axis=0)
                rc = float(np.linalg.norm(ring_cent - cat_center))
                nodes.append(PocketPharmacophoreNode(
                    node_id=f"sc:{cn}:{rn}{rnum}:Aromatic", family="Aromatic", source="sidechain",
                    mutability=sc_mut, chain=cn, resnum=rnum, resname=rn,
                    atom_names=tuple(x[0] for x in r_atoms),
                    coords=(round(float(ring_cent[0]), 3), round(float(ring_cent[1]), 3), round(float(ring_cent[2]), 3)),
                    direction=_ring_normal(ring_pts),
                    r_cat_A=round(rc, 3), zone=_radial_zone(rc),
                    burial_index=_compute_burial_index(ring_cent, all_env_coords),
                    is_interface=is_iface,
                ))

    return ActiveSitePharmacophore(
        structure_path=str(structure_path),
        catalytic_center=(round(float(cat_center[0]), 3), round(float(cat_center[1]), 3), round(float(cat_center[2]), 3)),
        cofactor_names=sorted(set(cof_names)),
        metal_names=sorted(set(metal_names)),
        nodes=nodes,
        n_sidechain_nodes=sum(1 for n in nodes if n.source == "sidechain"),
        n_backbone_nodes=sum(1 for n in nodes if n.source == "backbone"),
        n_cofactor_nodes=sum(1 for n in nodes if n.source == "cofactor"),
        n_metal_nodes=sum(1 for n in nodes if n.source == "metal"),
        n_interface_nodes=sum(1 for n in nodes if n.is_interface),
        cofactor_template_matched=cof_matched,
    )


# ---------------------------------------------------------------------------
# Bidirectional Enzyme-Ligand Modality Matching
# ---------------------------------------------------------------------------

def compute_modality_match(
    structure_path: str | Path,
    *,
    template_smiles: str | None = None,
    ligand_chain: str | None = None,
    reaction_mode: str | None = None,
    pocket_radius_A: float = 6.5,
    locked_positions: Sequence[int] = (),
    burial_threshold: float = 0.25,
) -> ModalityMatchResult:
    """Match the Enzyme Active-Site Pharmacophore (protein + cofactors + metals)
    against the Ligand Pharmacophore on a co-folded structure."""
    lig_prof = profile_pose_pharmacophore(
        structure_path, template_smiles=template_smiles,
        ligand_chain=ligand_chain, reaction_mode=reaction_mode,
    )
    enz_pharm = extract_pocket_pharmacophore(
        structure_path, ligand_chain=ligand_chain,
        pocket_radius_A=pocket_radius_A, locked_positions=locked_positions,
    )

    cat_center = np.array(enz_pharm.catalytic_center, dtype=float)
    enz_coords = np.array([n.coords for n in enz_pharm.nodes], dtype=float) if enz_pharm.nodes else np.zeros((0, 3))

    # Build heavy-atom environment coords for ligand feature burial check
    st = gemmi.read_structure(str(structure_path))
    env_pts = [
        np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
        for ch in st[0] if ch.name.strip() != lig_prof.ligand_chain
        for res in ch if res.name.strip() != "HOH"
        for a in res if a.element.name != "H"
    ]
    env_arr = np.array(env_pts, dtype=float) if env_pts else np.zeros((0, 3))

    matched_by_source = {"sidechain": 0, "backbone": 0, "cofactor": 0, "metal": 0}
    buried_total, buried_matched = 0, 0
    all_total, all_matched = 0, 0
    hbond_total, hbond_matched = 0, 0
    unmatched_buried: list[str] = []
    zone12_traps: list[str] = []

    zone_hist_lig: dict[str, dict[str, int]] = {f"Zone{i}": {} for i in range(1, 5)}
    zone_hist_enz: dict[str, dict[str, int]] = {f"Zone{i}": {} for i in range(1, 5)}
    for nd in enz_pharm.nodes:
        zone_hist_enz[nd.zone][nd.family] = zone_hist_enz[nd.zone].get(nd.family, 0) + 1

    for fs in lig_prof.feature_satisfactions:
        f = fs.feature
        fxyz = np.array(f.coords, dtype=float)
        r_cat = float(np.linalg.norm(fxyz - cat_center))
        lz = _radial_zone(r_cat)
        zone_hist_lig[lz][f.family] = zone_hist_lig[lz].get(f.family, 0) + 1

        f_burial = _compute_burial_index(fxyz, env_arr)
        is_buried = f_burial >= burial_threshold
        comp_fams = COMPLEMENTARY_TYPES.get(f.family, ())
        cutoff = INTERACTION_CUTOFFS.get(f.family, 4.0)

        # Find best complementary enzyme node (including cofactor & metal!)
        best_node: PocketPharmacophoreNode | None = None
        best_dist = 999.0
        if len(enz_coords):
            dists = np.linalg.norm(enz_coords - fxyz[None, :], axis=-1)
            for idx in np.where(dists <= max(cutoff, 4.5))[0]:
                nd = enz_pharm.nodes[int(idx)]
                d = float(dists[int(idx)])
                eff_cut = 2.8 if nd.family == "Metal" else cutoff
                if nd.family not in comp_fams or d > eff_cut:
                    continue
                # Directional check on polar H-bonds (both ligand and enzyme vectors!)
                if f.family in ("Donor", "Acceptor") and nd.family in ("Donor", "Acceptor") and d > 1e-6:
                    v_l2e = (np.array(nd.coords) - fxyz) / d
                    if f.direction is not None and float(np.dot(np.array(f.direction), v_l2e)) < -0.15:
                        continue
                    if nd.direction is not None and float(np.dot(np.array(nd.direction), -v_l2e)) < -0.15:
                        continue
                if d < best_dist:
                    best_dist = d
                    best_node = nd

                # Zone 1-2 trap check: distal carboxylate grabbed by a catalytic-core Pos/Donor node!
                if f.group_label == "distal_carboxylate" and nd.zone in ("Zone1", "Zone2") and nd.family in ("PosIonizable", "Donor"):
                    zone12_traps.append(f"{nd.chain}:{nd.resname}{nd.resnum}({nd.zone}:{nd.family})<->distal_carboxylate")

        all_total += 1
        if f.family in ("Donor", "Acceptor") and is_buried:
            hbond_total += 1
        if is_buried:
            buried_total += 1

        if best_node is not None:
            all_matched += 1
            matched_by_source[best_node.source] = matched_by_source.get(best_node.source, 0) + 1
            if is_buried:
                buried_matched += 1
            if f.family in ("Donor", "Acceptor") and is_buried:
                hbond_matched += 1
        elif is_buried and f.family in ("Donor", "Acceptor", "PosIonizable", "NegIonizable"):
            unmatched_buried.append(f"{f.group_label}:{f.family}({lz},burial={f_burial:.2f})")

    zone12_traps = sorted(set(zone12_traps))
    trap_score = min(1.0, len(zone12_traps) / 2.0)

    return ModalityMatchResult(
        structure_path=str(structure_path),
        nac_cf=lig_prof.nac.combined_clash_free if lig_prof.nac else None,
        nac_raw=lig_prof.nac.combined_raw if lig_prof.nac else None,
        buried_ligand_match_rate=round(buried_matched / max(1, buried_total), 4),
        all_ligand_match_rate=round(all_matched / max(1, all_total), 4),
        directional_hbond_match_rate=round(hbond_matched / max(1, hbond_total), 4) if hbond_total else 1.0,
        zone12_trap_score=round(trap_score, 4),
        matched_by_source=matched_by_source,
        unmatched_buried_features=unmatched_buried,
        zone12_traps=zone12_traps,
        zone_histogram_enz=zone_hist_enz,
        zone_histogram_lig=zone_hist_lig,
        enzyme_node_counts={
            "sidechain": enz_pharm.n_sidechain_nodes,
            "backbone": enz_pharm.n_backbone_nodes,
            "cofactor": enz_pharm.n_cofactor_nodes,
            "metal": enz_pharm.n_metal_nodes,
            "interface": enz_pharm.n_interface_nodes,
        },
        ligand_extraction_valid=bool(lig_prof.validity.passed) if lig_prof.validity else True,
    )


def _modality_worker(spec: dict[str, Any]) -> dict[str, Any]:
    paths = spec["structure_paths"]
    res = [
        compute_modality_match(
            p,
            template_smiles=spec.get("template_smiles"),
            ligand_chain=spec.get("ligand_chain"),
            reaction_mode=spec.get("reaction_mode"),
            pocket_radius_A=spec.get("pocket_radius_A", 6.5),
            locked_positions=spec.get("locked_positions", ()),
        )
        for p in paths
    ]
    n = len(res)
    nacs = [r.nac_cf for r in res if r.nac_cf is not None]
    src_totals = {k: sum(r.matched_by_source.get(k, 0) for r in res) for k in ("sidechain", "backbone", "cofactor", "metal")}
    return {
        "label": spec["label"],
        "n_poses": n,
        "mean_nac_cf": round(float(np.mean(nacs)), 4) if nacs else None,
        "mean_buried_match": round(float(np.mean([r.buried_ligand_match_rate for r in res])), 4),
        "mean_directional_hbond": round(float(np.mean([r.directional_hbond_match_rate for r in res])), 4),
        "mean_zone12_trap": round(float(np.mean([r.zone12_trap_score for r in res])), 4),
        "matched_by_source_total": src_totals,
        "mean_enzyme_nodes": {
            k: round(float(np.mean([r.enzyme_node_counts[k] for r in res])), 1)
            for k in ("sidechain", "backbone", "cofactor", "metal", "interface")
        },
        "n_valid_lig": sum(1 for r in res if r.ligand_extraction_valid),
        "sample_traps": sorted({t for r in res for t in r.zone12_traps})[:5],
        "sample_unmatched_buried": sorted({u for r in res for u in r.unmatched_buried_features})[:6],
    }


def match_many_ensembles_parallel(
    ensemble_specs: Sequence[dict[str, Any]],
    *,
    max_workers: int | None = None,
) -> list[dict[str, Any]]:
    """Run Enzyme-Ligand Modality Matching across many ensembles in parallel."""
    if not ensemble_specs:
        return []
    if max_workers is None:
        max_workers = min(16, max(1, (os.cpu_count() or 4) // 2))
    n_workers = min(max_workers, len(ensemble_specs))
    if n_workers <= 1:
        return [_modality_worker(s) for s in ensemble_specs]
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        return list(pool.map(_modality_worker, ensemble_specs))


# Backward-compatible aliases
EnzymePharmacophoreNode = PocketPharmacophoreNode
EnzymePocketPharmacophore = ActiveSitePharmacophore
extract_enzyme_pharmacophore = extract_pocket_pharmacophore
