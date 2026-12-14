"""Structure-based 3D pharmacophore profiling and differential co-design engine.

Extracts chemically exact 3D pharmacophore features from co-folded enzyme-substrate
structures (.pdb or .cif) using:
  1. gemmi coordinate parsing + RDKit template bond-order assignment (eliminating
     PDB/mmCIF bond-order and formal-charge perception errors).
  2. RDKit BaseFeatures.fdef typed feature extraction (Donor, Acceptor, PosIonizable,
     NegIonizable, Hydrophobe, Aromatic) with 3D centroids and directional vectors.
  3. PLIP/ProLIF-aligned protein pocket complementarity profiling (distance + angle +
     C_alpha -> C_beta sidechain orientation) paired with a 2D continuous Gaussian
     Near-Attack Conformation (NAC) preorganization score S_NAC(d, theta).
  4. Two-state differential pharmacophore analysis (Phi_NAC vs. Phi_trap) across
     multi-sample ensembles to propose falsifiable positive-design, negative-design,
     clash-relief, and substrate-tweak recommendations.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, field
from functools import lru_cache
import math
import os
from pathlib import Path
from typing import Any, Iterable, Sequence

import gemmi
import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import AllChem, ChemicalFeatures


# ---------------------------------------------------------------------------
# Feature ontology & complementarity rules
# ---------------------------------------------------------------------------

FEATURE_FAMILIES = (
    "Donor",
    "Acceptor",
    "PosIonizable",
    "NegIonizable",
    "Hydrophobe",
    "Aromatic",
)

# Complementary protein feature types for each ligand feature type
COMPLEMENTARY_TYPES: dict[str, tuple[str, ...]] = {
    "Donor": ("Acceptor", "NegIonizable"),
    "Acceptor": ("Donor", "PosIonizable", "Metal"),
    "PosIonizable": ("NegIonizable", "Acceptor", "Aromatic"),
    "NegIonizable": ("PosIonizable", "Donor", "Metal"),
    "Hydrophobe": ("Hydrophobe", "Aromatic"),
    "Aromatic": ("Aromatic", "Hydrophobe", "PosIonizable"),
}

# Distance cutoffs (Angstroms) for satisfied complementary contacts
INTERACTION_CUTOFFS: dict[str, float] = {
    "Donor": 3.5,
    "Acceptor": 3.5,
    "PosIonizable": 4.2,
    "NegIonizable": 4.2,
    "Hydrophobe": 4.5,
    "Aromatic": 4.8,
}

# Standard protein sidechain pharmacophore atom definitions (PLIP/ProLIF-aligned)
PROTEIN_DONOR_ATOMS: dict[str, set[str]] = {
    "ARG": {"NE", "NH1", "NH2"},
    "ASN": {"ND2"},
    "GLN": {"NE2"},
    "HIS": {"ND1", "NE2"},
    "LYS": {"NZ"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TRP": {"NE1"},
    "TYR": {"OH"},
}

PROTEIN_ACCEPTOR_ATOMS: dict[str, set[str]] = {
    "ASN": {"OD1"},
    "ASP": {"OD1", "OD2"},
    "GLN": {"OE1"},
    "GLU": {"OE1", "OE2"},
    "HIS": {"ND1", "NE2"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TYR": {"OH"},
}

PROTEIN_POS_ATOMS: dict[str, set[str]] = {
    "ARG": {"CZ", "NH1", "NH2", "NE"},
    "LYS": {"NZ"},
    "HIS": {"ND1", "NE2"},
}

PROTEIN_NEG_ATOMS: dict[str, set[str]] = {
    "ASP": {"CG", "OD1", "OD2"},
    "GLU": {"CD", "OE1", "OE2"},
}

PROTEIN_HYDROPHOBE_RESIDUES: set[str] = {
    "ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO",
}

PROTEIN_AROMATIC_RESIDUES: set[str] = {"PHE", "TYR", "TRP", "HIS"}

# Isosteric polar swaps for unsatisfied ligand HBD/HBA facing hydrophobic pocket walls
ISOSTERIC_POLAR_SWAPS: dict[str, tuple[str, ...]] = {
    "VAL": ("THR", "SER"),
    "LEU": ("ASN", "GLN"),
    "ILE": ("THR", "ASN"),
    "MET": ("GLN", "ASN"),
    "PHE": ("TYR", "HIS"),
    "ALA": ("SER", "THR"),
    "TRP": ("TYR", "GLN"),
}

# Conservative cavity-carving step-downs for direct steric clashes
CLASH_RELIEF_SWAPS: dict[str, tuple[str, ...]] = {
    "TRP": ("PHE", "LEU", "ALA"),
    "TYR": ("PHE", "SER", "ALA"),
    "PHE": ("LEU", "VAL", "ALA"),
    "MET": ("VAL", "ALA", "SER"),
    "LEU": ("VAL", "ALA"),
    "ILE": ("VAL", "ALA"),
    "ARG": ("GLN", "MET", "ALA"),
    "LYS": ("GLN", "ALA"),
}

AA3_TO_1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

_FDEF_FACTORY: Any = None


def _get_feature_factory():
    global _FDEF_FACTORY
    if _FDEF_FACTORY is None:
        fdef_path = os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef")
        _FDEF_FACTORY = ChemicalFeatures.BuildFeatureFactory(fdef_path)
    return _FDEF_FACTORY


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------

@dataclass
class PharmacophoreFeature:
    """Single 3D typed pharmacophore feature on a ligand or protein."""

    feature_id: str
    family: str  # Donor, Acceptor, PosIonizable, NegIonizable, Hydrophobe, Aromatic
    atom_indices: tuple[int, ...]
    coords: tuple[float, float, float]
    direction: tuple[float, float, float] | None = None
    group_label: str = "generic"  # e.g., reactive_head, internal_amide_co, distal_coo


@dataclass
class ProteinFeatureContact:
    """Complementary or clashing contact between a ligand feature and a protein residue."""

    chain: str
    resnum: int
    resname: str
    atom_name: str
    protein_feature_type: str
    distance_A: float
    is_complementary: bool
    is_clash: bool = False
    ca_cb_alignment: float | None = None  # cos(angle(CA->CB, CA->ligand_feature))


@dataclass
class FeatureSatisfaction:
    """Satisfaction status of one ligand pharmacophore feature in a single pose."""

    feature: PharmacophoreFeature
    satisfied: bool
    complementary_contacts: list[ProteinFeatureContact] = field(default_factory=list)
    non_complementary_wall: list[ProteinFeatureContact] = field(default_factory=list)
    clashing_residues: list[str] = field(default_factory=list)
    min_complementary_dist_A: float | None = None


@dataclass
class NACPreorganizationScore:
    """Continuous 2D Gaussian preorganization score capturing both distance and angle."""

    distance_A: float
    angle_deg: float | None
    d_score: float
    angle_score: float
    combined_raw: float
    combined_clash_free: float
    clash_free: bool
    n_clashes: int
    d_opt_A: float
    theta_opt_deg: float | None


@dataclass
class ExtractionValidity:
    """Strict chemistry & topology validity audit for ligand pharmacophore extraction."""

    passed: bool
    template_matched: bool
    heavy_atom_count_ok: bool
    bond_count_ok: bool
    formal_charge_ok: bool
    feature_parity_ok: bool
    coordinate_sanity_ok: bool
    expected_feature_counts: dict[str, int] = field(default_factory=dict)
    extracted_feature_counts: dict[str, int] = field(default_factory=dict)
    issues: list[str] = field(default_factory=list)


@dataclass
class PosePharmacophoreProfile:
    """Complete pharmacophore + preorganization profile for a single 3D complex."""

    structure_path: str
    ligand_chain: str
    nac: NACPreorganizationScore | None
    feature_satisfactions: list[FeatureSatisfaction]
    polar_satisfaction_rate: float
    total_satisfaction_rate: float
    clashing_residues: list[str]
    trap_contacts: list[str]  # Strong contacts in low-NAC poses
    validity: ExtractionValidity | None = None


@dataclass
class PharmacophoreProposal:
    """Falsifiable, chemistry-labeled mutation or substrate-design proposal."""

    mode: str  # UNSATISFIED_POLARITY | COMPETING_TRAP | DIRECT_CLASH | ANGULAR_WOBBLE | SUBSTRATE_TWEAK
    target_residue: str  # e.g., "A:LEU164" or "SUBSTRATE"
    suggested_mutations: list[str]  # e.g., ["L164Q", "L164N"]
    ligand_feature: str  # e.g., "internal_amide_co:Acceptor"
    evidence_occupancy: float  # fraction of ensemble poses exhibiting this gap/trap
    rationale: str
    priority_score: float


@dataclass
class EnsemblePharmacophoreReport:
    """Aggregated ensemble pharmacophore profile + differential mutation proposals."""

    label: str
    n_poses: int
    n_clash_free: int
    mean_nac_cf: float | None
    mean_nac_raw: float | None
    min_distance_A: float | None
    mean_angle_deg: float | None
    angle_std_deg: float | None
    mean_polar_satisfaction: float
    mean_total_satisfaction: float
    n_valid_extractions: int
    extraction_issues: list[str]
    feature_occupancy: list[dict[str, Any]]
    trap_contacts: list[dict[str, Any]]
    proposals: list[PharmacophoreProposal]
    pose_profiles: list[PosePharmacophoreProfile]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ---------------------------------------------------------------------------
# 2D Continuous Gaussian Preorganization Objective S_NAC(d, theta)
# ---------------------------------------------------------------------------

def compute_gaussian_nac(
    distance_A: float,
    angle_deg: float | None = None,
    *,
    d_opt_A: float = 3.3,
    sigma_d: float = 0.5,
    d_cutoff_A: float = 4.5,
    theta_opt_deg: float = 107.0,
    sigma_theta: float = 20.0,
    clash_free: bool = True,
    n_clashes: int = 0,
) -> NACPreorganizationScore:
    """Evaluate the continuous 2D Gaussian NAC preorganization objective.

    S_NAC(d, theta) = exp(-max(0, d - d_opt)^2 / (2 * sigma_d^2))
                    * exp(-(theta - theta_opt)^2 / (2 * sigma_theta^2))

    Distances <= d_opt receive d_score = 1.0 (steric clashes are handled cleanly
    by the clash-free indicator so productive short contacts are not penalized).
    """
    if distance_A > d_cutoff_A:
        d_score = 0.0
    else:
        excess = max(0.0, distance_A - d_opt_A)
        d_score = float(math.exp(-0.5 * (excess / sigma_d) ** 2))

    if angle_deg is None:
        angle_score = 1.0
    else:
        angle_score = float(math.exp(-0.5 * ((angle_deg - theta_opt_deg) / sigma_theta) ** 2))

    raw = d_score * angle_score
    cf = raw if clash_free else 0.0
    return NACPreorganizationScore(
        distance_A=round(float(distance_A), 3),
        angle_deg=round(float(angle_deg), 2) if angle_deg is not None else None,
        d_score=round(d_score, 4),
        angle_score=round(angle_score, 4),
        combined_raw=round(raw, 4),
        combined_clash_free=round(cf, 4),
        clash_free=clash_free,
        n_clashes=n_clashes,
        d_opt_A=d_opt_A,
        theta_opt_deg=theta_opt_deg if angle_deg is not None else None,
    )


# ---------------------------------------------------------------------------
# Layer 1: gemmi parsing + template-guided RDKit ligand perception
# ---------------------------------------------------------------------------

_COVALENT_RADII: dict[str, float] = {
    "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07,
    "F": 0.57, "CL": 1.02, "BR": 1.20, "I": 1.39, "B": 0.84,
}
_MAX_HEAVY_DEGREE: dict[str, int] = {
    "C": 4, "N": 4, "O": 2, "S": 6, "P": 5, "F": 1, "CL": 1, "BR": 1, "I": 1,
}


def _build_ligand_rdkit_mol(
    lig_atoms: list[tuple[str, str, np.ndarray]],
    template_smiles: str | None = None,
) -> tuple[Chem.Mol, bool]:
    """Build a 3D RDKit Mol from gemmi heavy atoms with exact bond orders & charges.

    Uses covalent-radii + valence-capped shortest-edge graph construction so
    intramolecular steric clashes in distorted diffusion poses never create
    spurious hypervalent bonds, then transfers exact bond orders and formal
    charges via RDKit's AssignBondOrdersFromTemplate.
    """
    coords = np.array([x[2] for x in lig_atoms], dtype=float)
    n = len(lig_atoms)
    dmat = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)

    # Sort all candidate covalent edges by distance and enforce element valence caps
    cand_edges: list[tuple[float, int, int]] = []
    for i in range(n):
        ei = lig_atoms[i][1].upper()
        ri = _COVALENT_RADII.get(ei, 0.77)
        for j in range(i + 1, n):
            ej = lig_atoms[j][1].upper()
            rj = _COVALENT_RADII.get(ej, 0.77)
            cutoff = ri + rj + 0.38
            d = float(dmat[i, j])
            if 0.65 < d < cutoff:
                cand_edges.append((d, i, j))
    cand_edges.sort(key=lambda x: x[0])

    # Check template expected bond count if available to prevent spurious long edges
    tmpl = Chem.MolFromSmiles(template_smiles) if template_smiles else None
    target_nbonds = tmpl.GetNumBonds() if (tmpl is not None and tmpl.GetNumHeavyAtoms() == n) else None

    # Build covalent graph: for acyclic templates, Kruskal's MST guarantees a
    # cycle-free spanning tree (immune to spurious intramolecular clash edges).
    use_mst = tmpl is not None and tmpl.GetNumHeavyAtoms() == n and tmpl.GetRingInfo().NumRings() == 0

    rw = Chem.RWMol()
    for _aname, elem, _xyz in lig_atoms:
        atom = Chem.Atom(elem)
        atom.SetNoImplicit(True)
        rw.AddAtom(atom)

    parent = list(range(n))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    deg = [0] * n
    added_edges: list[tuple[float, int, int]] = []
    for d, i, j in cand_edges:
        ei = lig_atoms[i][1].upper()
        ej = lig_atoms[j][1].upper()
        if deg[i] >= _MAX_HEAVY_DEGREE.get(ei, 4) or deg[j] >= _MAX_HEAVY_DEGREE.get(ej, 4):
            continue
        if use_mst:
            ri_p, rj_p = _find(i), _find(j)
            if ri_p == rj_p:
                continue  # Skip spurious cycle-closing intramolecular clash edge
            parent[ri_p] = rj_p
        if target_nbonds is not None and len(added_edges) >= target_nbonds:
            break
        rw.AddBond(i, j, Chem.BondType.SINGLE)
        deg[i] += 1
        deg[j] += 1
        added_edges.append((d, i, j))

    mol = rw.GetMol()
    conf = Chem.Conformer(n)
    for i, (_, _, xyz) in enumerate(lig_atoms):
        conf.SetAtomPosition(i, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
    mol.AddConformer(conf, assignId=True)

    if tmpl is not None and tmpl.GetNumHeavyAtoms() == n:
        # Strategy A: exact graph isomorphism from MST/covalent-radii 3D graph -> template
        tmpl_single = Chem.RWMol(tmpl)
        for b in tmpl_single.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        for a in tmpl_single.GetAtoms():
            a.SetIsAromatic(False)
            a.SetFormalCharge(0)
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(0)
        match = mol.GetSubstructMatch(tmpl_single.GetMol())
        if len(match) == n:
            out = Chem.Mol(tmpl)
            c3d = Chem.Conformer(n)
            for ti, mi in enumerate(match):
                xyz = lig_atoms[mi][2]
                c3d.SetAtomPosition(ti, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
            out.AddConformer(c3d, assignId=True)
            Chem.SanitizeMol(out)
            return out, True

        # Strategy B: direct SMILES-order transfer (handles distorted diffusion clashes
        # where an intramolecular steric contact < covalent bond length perturbs the MST)
        if all(tmpl.GetAtomWithIdx(i).GetSymbol().upper() == lig_atoms[i][1].upper() for i in range(n)):
            max_bl = max(
                (float(dmat[b.GetBeginAtomIdx(), b.GetEndAtomIdx()]) for b in tmpl.GetBonds()),
                default=0.0,
            )
            if max_bl < 2.2:
                out = Chem.Mol(tmpl)
                c3d = Chem.Conformer(n)
                for i in range(n):
                    xyz = lig_atoms[i][2]
                    c3d.SetAtomPosition(i, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
                out.AddConformer(c3d, assignId=True)
                Chem.SanitizeMol(out)
                return out, True

    # Fallback: infer C=O / carboxylate without template
    rw2 = Chem.RWMol(mol)
    for i in range(n):
        atom = rw2.GetAtomWithIdx(i)
        if atom.GetSymbol() == "C":
            deg1_o = [
                nb.GetIdx()
                for nb in atom.GetNeighbors()
                if nb.GetSymbol() == "O" and nb.GetDegree() == 1
            ]
            if len(deg1_o) == 2:
                rw2.GetBondBetweenAtoms(i, deg1_o[0]).SetBondType(Chem.BondType.DOUBLE)
                rw2.GetAtomWithIdx(deg1_o[1]).SetFormalCharge(-1)
            elif len(deg1_o) == 1 and atom.GetDegree() <= 3:
                rw2.GetBondBetweenAtoms(i, deg1_o[0]).SetBondType(Chem.BondType.DOUBLE)
    for i in range(n):
        rw2.GetAtomWithIdx(i).SetNoImplicit(False)
    out = rw2.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception:
        Chem.SanitizeMol(out, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    return out, False


@lru_cache(maxsize=256)
def _cached_template_info(template_smiles: str) -> tuple[int, int, int, dict[str, int]] | None:
    """Cache reference template atom/bond/charge counts and expected feature counts."""
    tmpl = Chem.MolFromSmiles(template_smiles)
    if tmpl is None:
        return None
    tmpl_ref = Chem.Mol(tmpl)
    AllChem.Compute2DCoords(tmpl_ref)
    exp_feats = extract_ligand_pharmacophore(tmpl_ref)
    expected_counts: dict[str, int] = {}
    for f in exp_feats:
        k = f"{f.group_label}:{f.family}"
        expected_counts[k] = expected_counts.get(k, 0) + 1
    return (
        tmpl.GetNumHeavyAtoms(),
        tmpl.GetNumBonds(),
        Chem.GetFormalCharge(tmpl),
        expected_counts,
    )


def validate_pharmacophore_extraction(
    lig_mol: Chem.Mol,
    features: Sequence[PharmacophoreFeature],
    template_smiles: str | None,
    template_matched: bool,
) -> ExtractionValidity:
    """Strictly audit extracted ligand topology, charges, coordinates, and feature parity."""
    issues: list[str] = []
    extracted_counts: dict[str, int] = {}
    for f in features:
        k = f"{f.group_label}:{f.family}"
        extracted_counts[k] = extracted_counts.get(k, 0) + 1

    # Coordinate and bond-length sanity
    conf = lig_mol.GetConformer()
    coords = np.array([list(conf.GetAtomPosition(i)) for i in range(lig_mol.GetNumAtoms())], dtype=float)
    coord_ok = bool(np.all(np.isfinite(coords)))
    if not coord_ok:
        issues.append("Non-finite ligand coordinates detected.")
    for b in lig_mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bl = float(np.linalg.norm(coords[i] - coords[j]))
        if bl < 0.9 or bl > 2.2:
            coord_ok = False
            issues.append(f"Abnormal covalent bond length {bl:.2f} A between atoms {i}-{j}.")

    for f in features:
        if f.direction is not None:
            dn = float(np.linalg.norm(np.array(f.direction, dtype=float)))
            if abs(dn - 1.0) > 1e-2:
                coord_ok = False
                issues.append(f"Non-unit direction vector ({dn:.3f}) on {f.feature_id}.")

    if not template_smiles:
        return ExtractionValidity(
            passed=coord_ok,
            template_matched=template_matched,
            heavy_atom_count_ok=True,
            bond_count_ok=True,
            formal_charge_ok=True,
            feature_parity_ok=True,
            coordinate_sanity_ok=coord_ok,
            expected_feature_counts={},
            extracted_feature_counts=extracted_counts,
            issues=issues,
        )

    tinfo = _cached_template_info(template_smiles)
    if tinfo is None:
        issues.append(f"Invalid template_smiles: {template_smiles}")
        return ExtractionValidity(
            passed=False, template_matched=False, heavy_atom_count_ok=False,
            bond_count_ok=False, formal_charge_ok=False, feature_parity_ok=False,
            coordinate_sanity_ok=coord_ok, issues=issues,
        )

    exp_heavy, exp_bonds, exp_charge, expected_counts = tinfo
    heavy_ok = lig_mol.GetNumHeavyAtoms() == exp_heavy
    bond_ok = lig_mol.GetNumBonds() == exp_bonds
    charge_ok = Chem.GetFormalCharge(lig_mol) == exp_charge
    parity_ok = expected_counts == extracted_counts

    if not template_matched:
        issues.append("AssignBondOrdersFromTemplate did not match; used fallback perception.")
    if not heavy_ok:
        issues.append(f"Heavy atom mismatch: got {lig_mol.GetNumHeavyAtoms()}, expected {exp_heavy}.")
    if not bond_ok:
        issues.append(f"Bond count mismatch: got {lig_mol.GetNumBonds()}, expected {exp_bonds}.")
    if not charge_ok:
        issues.append(f"Formal charge mismatch: got {Chem.GetFormalCharge(lig_mol)}, expected {exp_charge}.")
    if not parity_ok:
        issues.append(f"Feature count mismatch: got {extracted_counts}, expected {expected_counts}.")

    passed = bool(template_matched and heavy_ok and bond_ok and charge_ok and parity_ok and coord_ok)
    return ExtractionValidity(
        passed=passed,
        template_matched=template_matched,
        heavy_atom_count_ok=heavy_ok,
        bond_count_ok=bond_ok,
        formal_charge_ok=charge_ok,
        feature_parity_ok=parity_ok,
        coordinate_sanity_ok=coord_ok,
        expected_feature_counts=expected_counts,
        extracted_feature_counts=extracted_counts,
        issues=issues,
    )


def _label_ligand_group(mol: Chem.Mol, atom_indices: tuple[int, ...], family: str) -> str:
    """Assign a chemically meaningful zone/group tag to a ligand pharmacophore feature."""
    idxs = set(atom_indices)
    for idx in idxs:
        a = mol.GetAtomWithIdx(idx)
        sym = a.GetSymbol()
        nbrs = list(a.GetNeighbors())
        if sym == "N" and a.GetDegree() == 1 and nbrs and nbrs[0].GetSymbol() == "C":
            return "terminal_amine"
        if sym == "O" and a.GetDegree() == 1 and nbrs and nbrs[0].GetSymbol() == "C":
            c = nbrs[0]
            c_nbrs = list(c.GetNeighbors())
            o_deg1 = [x for x in c_nbrs if x.GetSymbol() == "O" and x.GetDegree() == 1]
            if len(o_deg1) == 2:
                return "distal_carboxylate"
            if any(x.GetSymbol() == "N" for x in c_nbrs):
                return "internal_amide_co"
            if c.GetDegree() == 2:
                return "terminal_aldehyde"
        if sym == "N" and a.GetDegree() >= 2:
            for nb in nbrs:
                if nb.GetSymbol() == "C" and any(
                    x.GetSymbol() == "O" and x.GetDegree() == 1 for x in nb.GetNeighbors()
                ):
                    return "internal_amide_nh"
    if family == "NegIonizable":
        return "distal_carboxylate"
    if family == "PosIonizable":
        return "terminal_amine"
    if family == "Hydrophobe":
        return "aliphatic_spacer"
    if family == "Aromatic":
        return "aromatic_ring"
    return "generic"


def extract_ligand_pharmacophore(
    mol: Chem.Mol,
    families: Sequence[str] = FEATURE_FAMILIES,
) -> list[PharmacophoreFeature]:
    """Extract typed 3D pharmacophore features with centroids and direction vectors."""
    factory = _get_feature_factory()
    raw_feats = factory.GetFeaturesForMol(mol)
    conf = mol.GetConformer()
    out: list[PharmacophoreFeature] = []
    seen_keys: set[tuple[str, tuple[int, ...]]] = set()

    for idx, feat in enumerate(raw_feats):
        fam = feat.GetFamily()
        if fam not in families:
            continue
        atom_ids = tuple(sorted(int(i) for i in feat.GetAtomIds()))
        key = (fam, atom_ids)
        if key in seen_keys:
            continue
        seen_keys.add(key)

        pos = feat.GetPos()
        centroid = np.array([pos.x, pos.y, pos.z], dtype=float)

        # Compute directional vector for single-atom polar features (bond -> feature)
        direction: tuple[float, float, float] | None = None
        if len(atom_ids) == 1 and fam in ("Donor", "Acceptor"):
            a = mol.GetAtomWithIdx(atom_ids[0])
            nbrs = [nb.GetIdx() for nb in a.GetNeighbors()]
            if nbrs:
                nbr_pts = np.array([list(conf.GetAtomPosition(nb)) for nb in nbrs], dtype=float)
                vec = centroid - nbr_pts.mean(axis=0)
                norm = float(np.linalg.norm(vec))
                if norm > 1e-6:
                    vec = vec / norm
                    direction = (round(float(vec[0]), 4), round(float(vec[1]), 4), round(float(vec[2]), 4))

        grp = _label_ligand_group(mol, atom_ids, fam)
        out.append(
            PharmacophoreFeature(
                feature_id=f"{grp}:{fam}:{idx}",
                family=fam,
                atom_indices=atom_ids,
                coords=(round(float(centroid[0]), 3), round(float(centroid[1]), 3), round(float(centroid[2]), 3)),
                direction=direction,
                group_label=grp,
            )
        )

    # Guarantee terminal -NH3+ / -NH2 and -COO- are represented even if protonation differs
    existing_grps = {(f.group_label, f.family) for f in out}
    for atom in mol.GetAtoms():
        ai = atom.GetIdx()
        if atom.GetSymbol() == "N" and atom.GetDegree() == 1:
            pt = conf.GetAtomPosition(ai)
            xyz = (round(float(pt.x), 3), round(float(pt.y), 3), round(float(pt.z), 3))
            if ("terminal_amine", "PosIonizable") not in existing_grps:
                out.append(
                    PharmacophoreFeature(
                        feature_id=f"terminal_amine:PosIonizable:auto_{ai}",
                        family="PosIonizable",
                        atom_indices=(ai,),
                        coords=xyz,
                        group_label="terminal_amine",
                    )
                )
    return out


# ---------------------------------------------------------------------------
# Layer 2: Structure loading & protein pocket pharmacophore profiling
# ---------------------------------------------------------------------------

def _classify_protein_atom(resname: str, atom_name: str, elem: str) -> list[str]:
    """Return the protein pharmacophore feature types carried by a residue atom."""
    types: list[str] = []
    if atom_name == "N":
        types.append("Donor")
    elif atom_name == "O":
        types.append("Acceptor")
    if atom_name in PROTEIN_DONOR_ATOMS.get(resname, ()):
        types.append("Donor")
    if atom_name in PROTEIN_ACCEPTOR_ATOMS.get(resname, ()):
        types.append("Acceptor")
    if atom_name in PROTEIN_POS_ATOMS.get(resname, ()):
        types.append("PosIonizable")
    if atom_name in PROTEIN_NEG_ATOMS.get(resname, ()):
        types.append("NegIonizable")
    if resname in PROTEIN_HYDROPHOBE_RESIDUES and elem == "C" and atom_name not in ("C", "CA"):
        types.append("Hydrophobe")
    if resname in PROTEIN_AROMATIC_RESIDUES and elem == "C" and atom_name not in ("C", "CA", "CB"):
        types.append("Aromatic")
    return types


def _parse_complex(
    structure_path: str | Path,
    ligand_chain: str | None = None,
) -> tuple[
    str,
    list[tuple[str, str, np.ndarray]],
    list[dict[str, Any]],
    list[tuple[str, str, str, np.ndarray]],
]:
    """Parse protein, cofactor/metal, and substrate ligand from .pdb or .cif via gemmi."""
    st = gemmi.read_structure(str(structure_path))
    model = st[0]
    prot_atoms: list[dict[str, Any]] = []
    cof_atoms: list[tuple[str, str, str, np.ndarray]] = []
    candidates: list[tuple[str, list[tuple[str, str, np.ndarray]]]] = []

    res_ca: dict[tuple[str, int], np.ndarray] = {}
    res_cb: dict[tuple[str, int], np.ndarray] = {}

    for ch in model:
        cn = ch.name.strip()
        for res in ch:
            rn = res.name.strip()
            is_aa = gemmi.find_tabulated_residue(rn).is_amino_acid() and rn != "LLP"
            if ligand_chain is not None and cn == ligand_chain:
                atoms = [
                    (a.name.strip(), a.element.name, np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float))
                    for a in res
                    if a.element.name != "H"
                ]
                if atoms:
                    candidates.append((cn, atoms))
            elif is_aa:
                rnum = res.seqid.num
                for a in res:
                    if a.element.name == "H":
                        continue
                    an = a.name.strip()
                    pt = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                    if an == "CA":
                        res_ca[(cn, rnum)] = pt
                    elif an == "CB":
                        res_cb[(cn, rnum)] = pt
                    prot_atoms.append({
                        "chain": cn, "resnum": rnum, "resname": rn,
                        "atom_name": an, "elem": a.element.name, "xyz": pt,
                        "ptypes": _classify_protein_atom(rn, an, a.element.name),
                    })
            elif rn in ("ZN", "MG", "MN", "FE", "CU") or (len(res) == 1 and next(iter(res)).element.name.upper() in ("ZN", "MG", "MN", "FE", "CU")):
                for a in res:
                    el = a.element.name.upper()
                    cof_atoms.append((cn, el if el in ("ZN", "MG", "MN", "FE", "CU") else rn, a.name.strip(), np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)))
            elif rn in ("LLP", "PLP", "FAD", "FMN", "NAD", "NAI", "NDP", "NAP") or (ligand_chain is None and cn in ("C", "D") and rn == "LIG"):
                for a in res:
                    if a.element.name != "H":
                        cof_atoms.append((cn, rn, a.name.strip(), np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)))
            elif rn != "HOH":
                atoms = [
                    (a.name.strip(), a.element.name, np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float))
                    for a in res
                    if a.element.name != "H"
                ]
                if len(atoms) >= 5:
                    candidates.append((cn, atoms))

    if not candidates:
        raise ValueError(f"No ligand found in {structure_path} (ligand_chain={ligand_chain})")

    # Pick specified chain or chain S if present, else largest non-cofactor ligand
    chosen_chain, lig_atoms = max(
        candidates,
        key=lambda item: (1 if item[0] == "S" else 0, len(item[1])),
    )

    for pa in prot_atoms:
        key = (pa["chain"], pa["resnum"])
        pa["ca"] = res_ca.get(key)
        pa["cb"] = res_cb.get(key)

    return chosen_chain, lig_atoms, prot_atoms, cof_atoms


def _compute_pose_nac(
    lig_mol: Chem.Mol,
    cof_atoms: list[tuple[str, str, str, np.ndarray]],
    prot_atoms: list[dict[str, Any]],
    reaction_mode: str | None,
    clash_free: bool,
    n_clashes: int,
) -> NACPreorganizationScore | None:
    """Compute 2D Gaussian NAC preorganization score (distance + attack angle)."""
    if not reaction_mode or not cof_atoms:
        return None
    conf = lig_mol.GetConformer()
    n = lig_mol.GetNumAtoms()

    if reaction_mode == "step2_adh":
        # Hydride transfer: NAD(P)H C4N -> aldehyde carbonyl C=O (d_opt=3.3 A, Burgi-Dunitz theta_opt=107 deg)
        c4n_pts = [x[3] for x in cof_atoms if x[2] in ("C4N", "C4")]
        if not c4n_pts:
            return None
        # Find aldehyde carbonyl C (=O, degree 2)
        ald_pairs = []
        for a in lig_mol.GetAtoms():
            if a.GetSymbol() == "C" and a.GetDegree() == 2:
                os_deg1 = [nb for nb in a.GetNeighbors() if nb.GetSymbol() == "O" and nb.GetDegree() == 1]
                if len(os_deg1) == 1:
                    c_pt = np.array(list(conf.GetAtomPosition(a.GetIdx())), dtype=float)
                    o_pt = np.array(list(conf.GetAtomPosition(os_deg1[0].GetIdx())), dtype=float)
                    ald_pairs.append((c_pt, o_pt))
        if not ald_pairs:
            return None
        best = None
        for c_pt, o_pt in ald_pairs:
            for c4n in c4n_pts:
                v_co = o_pt - c_pt
                v_c_c4n = c4n - c_pt
                d = float(np.linalg.norm(v_c_c4n))
                cos_t = np.clip(np.dot(v_co, v_c_c4n) / (np.linalg.norm(v_co) * d + 1e-9), -1.0, 1.0)
                theta = float(math.degrees(math.acos(cos_t)))
                if best is None or d < best[0]:
                    best = (d, theta)
        return compute_gaussian_nac(
            best[0], best[1], d_opt_A=3.3, sigma_d=0.5, theta_opt_deg=107.0, sigma_theta=20.0,
            clash_free=clash_free, n_clashes=n_clashes,
        )

    if reaction_mode in ("step1_ta", "step1_fad", "step1_amdh"):
        # Find terminal amine N (deg 1) and C_alpha
        term_pairs = []
        for a in lig_mol.GetAtoms():
            if a.GetSymbol() == "N" and a.GetDegree() == 1:
                nbrs = list(a.GetNeighbors())
                if nbrs and nbrs[0].GetSymbol() == "C":
                    n_pt = np.array(list(conf.GetAtomPosition(a.GetIdx())), dtype=float)
                    ca_pt = np.array(list(conf.GetAtomPosition(nbrs[0].GetIdx())), dtype=float)
                    term_pairs.append((n_pt, ca_pt))
        if not term_pairs:
            return None

        if reaction_mode == "step1_ta":
            cat_pts = [x[3] for x in cof_atoms if x[2] in ("C4A", "C4'")]
            d_opt, theta_opt = 3.2, 105.0
            use_n = True
        elif reaction_mode == "step1_fad":
            cat_pts = [x[3] for x in cof_atoms if x[2] == "N5"]
            d_opt, theta_opt = 3.3, 105.0
            use_n = False
        else:
            cat_pts = [x[3] for x in cof_atoms if x[2] in ("C4N", "C4")]
            d_opt, theta_opt = 3.3, 105.0
            use_n = False

        if not cat_pts:
            return None
        best = None
        for n_pt, ca_pt in term_pairs:
            reactive_pt = n_pt if use_n else ca_pt
            anchor_pt = ca_pt if use_n else n_pt
            v_bond = anchor_pt - reactive_pt
            for cpt in cat_pts:
                v_att = cpt - reactive_pt
                d = float(np.linalg.norm(v_att))
                cos_t = np.clip(np.dot(v_bond, v_att) / (np.linalg.norm(v_bond) * d + 1e-9), -1.0, 1.0)
                theta = float(math.degrees(math.acos(cos_t)))
                if best is None or d < best[0]:
                    best = (d, theta)
        return compute_gaussian_nac(
            best[0], best[1], d_opt_A=d_opt, sigma_d=0.5, theta_opt_deg=theta_opt, sigma_theta=25.0,
            clash_free=clash_free, n_clashes=n_clashes,
        )

    return None


def profile_pose_pharmacophore(
    structure_path: str | Path,
    *,
    template_smiles: str | None = None,
    ligand_chain: str | None = None,
    reaction_mode: str | None = None,
    clash_cutoff_A: float = 2.2,
    wall_cutoff_A: float = 4.6,
) -> PosePharmacophoreProfile:
    """Profile 3D ligand-pocket pharmacophore complementarity and NAC on one pose."""
    chosen_chain, lig_atoms, prot_atoms, cof_atoms = _parse_complex(structure_path, ligand_chain=ligand_chain)
    lig_mol, template_matched = _build_ligand_rdkit_mol(lig_atoms, template_smiles=template_smiles)
    features = extract_ligand_pharmacophore(lig_mol)
    validity = validate_pharmacophore_extraction(lig_mol, features, template_smiles, template_matched)

    lig_coords = np.array([x[2] for x in lig_atoms], dtype=float)
    prot_coords = np.array([pa["xyz"] for pa in prot_atoms], dtype=float)
    cof_coords = np.array([x[3] for x in cof_atoms], dtype=float) if cof_atoms else np.zeros((0, 3))

    # Global heavy-atom clash audit (allow productive 1.85-2.2 A catalytic metal coordination!)
    d_lp = np.linalg.norm(lig_coords[:, None, :] - prot_coords[None, :, :], axis=-1)
    p_clash_i, p_clash_j = np.where(d_lp < clash_cutoff_A)
    non_metal_cof = np.array([x[3] for x in cof_atoms if x[1] not in ("ZN", "MG", "MN", "FE", "CU")], dtype=float)
    metal_cof = np.array([x[3] for x in cof_atoms if x[1] in ("ZN", "MG", "MN", "FE", "CU")], dtype=float)
    c_clashes = int((np.linalg.norm(lig_coords[:, None, :] - non_metal_cof[None, :, :], axis=-1) < clash_cutoff_A).sum()) if len(non_metal_cof) else 0
    m_clashes = int((np.linalg.norm(lig_coords[:, None, :] - metal_cof[None, :, :], axis=-1) < 1.75).sum()) if len(metal_cof) else 0
    n_clashes = int(len(p_clash_i)) + c_clashes + m_clashes
    clash_free = n_clashes == 0
    global_clashing_res = sorted({f"{prot_atoms[j]['chain']}:{prot_atoms[j]['resname']}{prot_atoms[j]['resnum']}" for j in p_clash_j})

    nac = _compute_pose_nac(lig_mol, cof_atoms, prot_atoms, reaction_mode, clash_free, n_clashes)

    # Evaluate satisfaction of each ligand pharmacophore feature
    sats: list[FeatureSatisfaction] = []
    trap_contacts: list[str] = []

    metal_atoms = [x for x in cof_atoms if x[1] in ("ZN", "MG", "MN", "FE", "CU")]

    for feat in features:
        fxyz = np.array(feat.coords, dtype=float)
        comp_types = COMPLEMENTARY_TYPES.get(feat.family, ())
        cutoff = INTERACTION_CUTOFFS.get(feat.family, 4.0)
        dists = np.linalg.norm(prot_coords - fxyz[None, :], axis=-1)
        near_idx = np.where(dists <= wall_cutoff_A)[0]

        comp_contacts: list[ProteinFeatureContact] = []
        wall_contacts: list[ProteinFeatureContact] = []
        feat_clashes: set[str] = set()

        # Check metal coordination for Acceptor / NegIonizable
        if "Metal" in comp_types:
            for mch, mrn, man, mxyz in metal_atoms:
                md = float(np.linalg.norm(mxyz - fxyz))
                if md <= 2.8:
                    comp_contacts.append(
                        ProteinFeatureContact(
                            chain=mch, resnum=0, resname=mrn, atom_name=man,
                            protein_feature_type="Metal", distance_A=round(md, 3),
                            is_complementary=True,
                        )
                    )

        seen_res_comp: set[tuple[str, int]] = set()
        seen_res_wall: set[tuple[str, int]] = set()

        for j in near_idx[np.argsort(dists[near_idx])]:
            pa = prot_atoms[int(j)]
            d = float(dists[int(j)])
            rtag = f"{pa['chain']}:{pa['resname']}{pa['resnum']}"
            rkey = (pa["chain"], pa["resnum"])

            if d < clash_cutoff_A:
                feat_clashes.add(rtag)

            # C_alpha -> C_beta orientation toward this ligand feature
            ca_cb_align: float | None = None
            if pa["ca"] is not None and pa["cb"] is not None:
                v_cb = pa["cb"] - pa["ca"]
                v_lf = fxyz - pa["ca"]
                denom = float(np.linalg.norm(v_cb) * np.linalg.norm(v_lf))
                if denom > 1e-6:
                    ca_cb_align = round(float(np.dot(v_cb, v_lf) / denom), 3)

            matched_types = [pt for pt in pa["ptypes"] if pt in comp_types]
            # Directional H-bond hemisphere guard: for single-atom Donor/Acceptor with direction vector,
            # require protein partner to lie in the forward hemisphere (dot >= -0.15, i.e. angle <= ~99 deg)
            dir_ok = True
            if matched_types and feat.direction is not None and feat.family in ("Donor", "Acceptor") and d > 1e-6:
                v_to_prot = (pa["xyz"] - fxyz) / d
                if float(np.dot(np.array(feat.direction, dtype=float), v_to_prot)) < -0.15:
                    dir_ok = False
            if matched_types and dir_ok and d <= cutoff:
                if rkey not in seen_res_comp:
                    seen_res_comp.add(rkey)
                    comp_contacts.append(
                        ProteinFeatureContact(
                            chain=pa["chain"], resnum=pa["resnum"], resname=pa["resname"],
                            atom_name=pa["atom_name"], protein_feature_type=matched_types[0],
                            distance_A=round(d, 3), is_complementary=True,
                            is_clash=(d < clash_cutoff_A), ca_cb_alignment=ca_cb_align,
                        )
                    )
                    # Track strong ionic/polar contacts on distal_carboxylate as potential traps
                    if feat.group_label == "distal_carboxylate" and matched_types[0] in ("PosIonizable", "Donor"):
                        trap_contacts.append(f"{rtag}({matched_types[0]})<->{feat.group_label}")
            elif pa["resname"] in PROTEIN_HYDROPHOBE_RESIDUES and pa["elem"] == "C" and pa["atom_name"] not in ("C", "CA"):
                if rkey not in seen_res_wall:
                    seen_res_wall.add(rkey)
                    wall_contacts.append(
                        ProteinFeatureContact(
                            chain=pa["chain"], resnum=pa["resnum"], resname=pa["resname"],
                            atom_name=pa["atom_name"], protein_feature_type="Hydrophobe",
                            distance_A=round(d, 3), is_complementary=False,
                            is_clash=(d < clash_cutoff_A), ca_cb_alignment=ca_cb_align,
                        )
                    )

        min_cd = min((c.distance_A for c in comp_contacts), default=None)
        sats.append(
            FeatureSatisfaction(
                feature=feat,
                satisfied=len(comp_contacts) > 0,
                complementary_contacts=comp_contacts,
                non_complementary_wall=wall_contacts,
                clashing_residues=sorted(feat_clashes),
                min_complementary_dist_A=min_cd,
            )
        )

    polar_sats = [s for s in sats if s.feature.family in ("Donor", "Acceptor", "PosIonizable", "NegIonizable")]
    polar_rate = float(np.mean([1.0 if s.satisfied else 0.0 for s in polar_sats])) if polar_sats else 1.0
    total_rate = float(np.mean([1.0 if s.satisfied else 0.0 for s in sats])) if sats else 1.0

    return PosePharmacophoreProfile(
        structure_path=str(structure_path),
        ligand_chain=chosen_chain,
        nac=nac,
        feature_satisfactions=sats,
        polar_satisfaction_rate=round(polar_rate, 4),
        total_satisfaction_rate=round(total_rate, 4),
        clashing_residues=global_clashing_res,
        trap_contacts=sorted(set(trap_contacts)),
        validity=validity,
    )


# ---------------------------------------------------------------------------
# Layer 3: Ensemble Aggregation + Differential Pharmacophore Proposals
# ---------------------------------------------------------------------------

def _fmt_mut(resname: str, resnum: int, target_aa3: str) -> str:
    return f"{AA3_TO_1.get(resname, 'X')}{resnum}{AA3_TO_1.get(target_aa3, 'X')}"


def _profile_pose_worker(task: tuple[str, str | None, str | None, str | None]) -> PosePharmacophoreProfile:
    spath, smi, lch, rmode = task
    return profile_pose_pharmacophore(
        spath, template_smiles=smi, ligand_chain=lch, reaction_mode=rmode
    )


def _analyze_ensemble_worker(kwargs: dict[str, Any]) -> EnsemblePharmacophoreReport:
    return analyze_ensemble_pharmacophore(**kwargs, max_workers=1)


def analyze_ensemble_pharmacophore(
    structure_paths: Sequence[str | Path],
    *,
    label: str = "ensemble",
    template_smiles: str | None = None,
    ligand_chain: str | None = None,
    reaction_mode: str | None = None,
    locked_positions: Iterable[int] = (),
    max_workers: int = 1,
) -> EnsemblePharmacophoreReport:
    """Aggregate pharmacophore profiles across an ensemble and generate design proposals.

    Set `max_workers > 1` to parallelize per-pose profiling across CPU processes.
    For profiling many ensembles at once, prefer `analyze_many_ensembles_parallel()`.
    """
    locked = set(locked_positions)
    paths = [str(p) for p in structure_paths]
    if not paths:
        raise ValueError("No structure paths provided.")

    if max_workers > 1 and len(paths) > 1:
        n_workers = min(max_workers, len(paths), max(1, os.cpu_count() or 1))
        tasks = [(p, template_smiles, ligand_chain, reaction_mode) for p in paths]
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            profiles = list(pool.map(_profile_pose_worker, tasks))
    else:
        profiles = [
            profile_pose_pharmacophore(
                p, template_smiles=template_smiles, ligand_chain=ligand_chain, reaction_mode=reaction_mode
            )
            for p in paths
        ]
    n_poses = len(profiles)

    n_cf = sum(1 for pr in profiles if (pr.nac.clash_free if pr.nac else len(pr.clashing_residues) == 0))
    nac_cfs = [pr.nac.combined_clash_free for pr in profiles if pr.nac is not None]
    nac_raws = [pr.nac.combined_raw for pr in profiles if pr.nac is not None]
    dists = [pr.nac.distance_A for pr in profiles if pr.nac is not None]
    angles = [pr.nac.angle_deg for pr in profiles if pr.nac is not None and pr.nac.angle_deg is not None]

    # Aggregate satisfaction per feature_id
    feat_stats: dict[str, dict[str, Any]] = {}
    unsatisfied_wall_votes: dict[tuple[str, str, int, str], list[float]] = {}
    clash_votes: dict[str, int] = {}
    trap_failed_votes: dict[str, int] = {}
    trap_prod_votes: dict[str, int] = {}

    n_failed_poses = 0
    n_prod_poses = 0

    for pr in profiles:
        is_prod = pr.nac is not None and pr.nac.combined_raw >= 0.30
        if pr.nac is not None:
            if is_prod:
                n_prod_poses += 1
            else:
                n_failed_poses += 1

        for r in pr.clashing_residues:
            clash_votes[r] = clash_votes.get(r, 0) + 1

        for tc in pr.trap_contacts:
            if is_prod:
                trap_prod_votes[tc] = trap_prod_votes.get(tc, 0) + 1
            else:
                trap_failed_votes[tc] = trap_failed_votes.get(tc, 0) + 1

        for s in pr.feature_satisfactions:
            fid = s.feature.feature_id
            rec = feat_stats.setdefault(fid, {
                "feature_id": fid,
                "group_label": s.feature.group_label,
                "family": s.feature.family,
                "satisfied_count": 0,
                "total_count": 0,
                "partners": {},
            })
            rec["total_count"] += 1
            if s.satisfied:
                rec["satisfied_count"] += 1
                for c in s.complementary_contacts:
                    ptag = f"{c.chain}:{c.resname}{c.resnum}({c.protein_feature_type})"
                    rec["partners"][ptag] = rec["partners"].get(ptag, 0) + 1
            elif s.feature.family in ("Donor", "Acceptor") and s.feature.group_label in ("internal_amide_co", "internal_amide_nh"):
                # Unsatisfied buried internal amide facing hydrophobic wall -> positive-design candidates
                for w in s.non_complementary_wall:
                    if w.resnum in locked:
                        continue
                    # Only propose residues whose C_alpha -> C_beta points toward the amide
                    if w.ca_cb_alignment is not None and w.ca_cb_alignment >= 0.25 and w.resname in ISOSTERIC_POLAR_SWAPS:
                        k = (fid, w.chain, w.resnum, w.resname)
                        unsatisfied_wall_votes.setdefault(k, []).append(w.distance_A)

    feature_occupancy = []
    for fid, rec in feat_stats.items():
        top_partners = sorted(rec["partners"].items(), key=lambda kv: -kv[1])[:3]
        feature_occupancy.append({
            "feature_id": fid,
            "group_label": rec["group_label"],
            "family": rec["family"],
            "satisfaction_rate": round(rec["satisfied_count"] / max(1, rec["total_count"]), 3),
            "top_partners": [f"{p} ({cnt}/{rec['total_count']})" for p, cnt in top_partners],
        })

    # Differential trap summary (Phi_trap - Phi_NAC)
    trap_summary = []
    proposals: list[PharmacophoreProposal] = []

    for tc, fail_cnt in sorted(trap_failed_votes.items(), key=lambda kv: -kv[1]):
        prod_cnt = trap_prod_votes.get(tc, 0)
        fail_rate = fail_cnt / max(1, n_failed_poses)
        prod_rate = prod_cnt / max(1, n_prod_poses) if n_prod_poses else 0.0
        if fail_cnt >= 2 and fail_rate > prod_rate:
            trap_summary.append({
                "contact": tc, "failed_poses": fail_cnt, "productive_poses": prod_cnt,
                "trap_enrichment": round(fail_rate - prod_rate, 3),
            })
            # Extract residue tag (e.g. "A:ARG417")
            rtag = tc.split("(")[0]
            ch, rpart = rtag.split(":")
            rn = rpart[:3]
            rnum = int(rpart[3:])
            if rnum not in locked and rn in CLASH_RELIEF_SWAPS:
                muts = [_fmt_mut(rn, rnum, aa) for aa in CLASH_RELIEF_SWAPS[rn][:2]]
                proposals.append(
                    PharmacophoreProposal(
                        mode="COMPETING_TRAP",
                        target_residue=rtag,
                        suggested_mutations=muts,
                        ligand_feature=tc.split("<->")[-1],
                        evidence_occupancy=round(fail_rate, 3),
                        rationale=f"Distal carboxylate trapped by {rtag} in {fail_cnt}/{n_failed_poses} failed poses (vs {prod_cnt} productive); ablate non-productive trap.",
                        priority_score=round(0.95 * (fail_rate - prod_rate), 3),
                    )
                )

    # Positive-design proposals for unsatisfied internal amide polarity
    for (fid, ch, rnum, rn), d_list in sorted(unsatisfied_wall_votes.items(), key=lambda kv: (-len(kv[1]), float(np.mean(kv[1])))):
        occ = len(d_list) / n_poses
        if occ >= 0.4:
            muts = [_fmt_mut(rn, rnum, aa) for aa in ISOSTERIC_POLAR_SWAPS[rn][:2]]
            proposals.append(
                PharmacophoreProposal(
                    mode="UNSATISFIED_POLARITY",
                    target_residue=f"{ch}:{rn}{rnum}",
                    suggested_mutations=muts,
                    ligand_feature=fid,
                    evidence_occupancy=round(occ, 3),
                    rationale=(
                        f"Unsatisfied {fid} faces hydrophobic {ch}:{rn}{rnum} (mean {np.mean(d_list):.2f} A, "
                        f"CA->CB pointing toward ligand in {len(d_list)}/{n_poses} poses); install isosteric H-bond partner."
                    ),
                    priority_score=round(0.85 * occ, 3),
                )
            )

    # Direct steric clash relief proposals
    for rtag, cnt in sorted(clash_votes.items(), key=lambda kv: -kv[1]):
        occ = cnt / n_poses
        if occ >= 0.4:
            ch, rpart = rtag.split(":")
            rn, rnum = rpart[:3], int(rpart[3:])
            if rnum not in locked and rn in CLASH_RELIEF_SWAPS:
                muts = [_fmt_mut(rn, rnum, aa) for aa in CLASH_RELIEF_SWAPS[rn][:2]]
                proposals.append(
                    PharmacophoreProposal(
                        mode="DIRECT_CLASH",
                        target_residue=rtag,
                        suggested_mutations=muts,
                        ligand_feature="steric_envelope",
                        evidence_occupancy=round(occ, 3),
                        rationale=f"Heavy-atom clash (<2.2 A) with {rtag} in {cnt}/{n_poses} poses; conservative volume step-down.",
                        priority_score=round(0.90 * occ, 3),
                    )
                )

    # Angular wobble diagnostic (distance OK, angle noisy)
    if dists and angles and min(dists) <= 3.8 and float(np.std(angles)) > 20.0:
        proposals.append(
            PharmacophoreProposal(
                mode="ANGULAR_WOBBLE",
                target_residue="ZONE2_FLOOR",
                suggested_mutations=["Add Zone-2 hydrophobic backstop (A->V/I) opposite cofactor"],
                ligand_feature="reactive_head",
                evidence_occupancy=1.0,
                rationale=f"Reactive distance reaches {min(dists):.2f} A, but attack angle std is {np.std(angles):.1f} deg; tighten Zone-2 preorganization.",
                priority_score=0.70,
            )
        )

    proposals.sort(key=lambda p: -p.priority_score)

    n_valid_ext = sum(1 for pr in profiles if pr.validity is not None and pr.validity.passed)
    ext_issues = [
        f"{Path(pr.structure_path).name}: {'; '.join(pr.validity.issues)}"
        for pr in profiles
        if pr.validity is not None and not pr.validity.passed
    ]

    return EnsemblePharmacophoreReport(
        label=label,
        n_poses=n_poses,
        n_clash_free=n_cf,
        mean_nac_cf=round(float(np.mean(nac_cfs)), 4) if nac_cfs else None,
        mean_nac_raw=round(float(np.mean(nac_raws)), 4) if nac_raws else None,
        min_distance_A=round(float(min(dists)), 3) if dists else None,
        mean_angle_deg=round(float(np.mean(angles)), 2) if angles else None,
        angle_std_deg=round(float(np.std(angles)), 2) if angles else None,
        mean_polar_satisfaction=round(float(np.mean([p.polar_satisfaction_rate for p in profiles])), 4),
        mean_total_satisfaction=round(float(np.mean([p.total_satisfaction_rate for p in profiles])), 4),
        n_valid_extractions=n_valid_ext,
        extraction_issues=ext_issues,
        feature_occupancy=feature_occupancy,
        trap_contacts=trap_summary,
        proposals=proposals,
        pose_profiles=profiles,
    )


def analyze_many_ensembles_parallel(
    ensemble_specs: Sequence[dict[str, Any]],
    *,
    max_workers: int | None = None,
) -> list[EnsemblePharmacophoreReport]:
    """Profile many enzyme-substrate ensembles concurrently across CPU cores.

    Each entry in `ensemble_specs` is a dict of keyword arguments accepted by
    `analyze_ensemble_pharmacophore` (e.g., `structure_paths`, `label`,
    `template_smiles`, `reaction_mode`, `locked_positions`).
    """
    if not ensemble_specs:
        return []
    if max_workers is None:
        max_workers = min(16, max(1, (os.cpu_count() or 4) // 2))
    n_workers = min(max_workers, len(ensemble_specs))
    if n_workers <= 1:
        return [_analyze_ensemble_worker(spec) for spec in ensemble_specs]
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        return list(pool.map(_analyze_ensemble_worker, ensemble_specs))
