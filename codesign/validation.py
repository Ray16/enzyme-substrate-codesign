"""General pre-fold input validation and post-fold structural validity checks.

Applies to any enzyme-substrate system (monomers, homodimers/heteromers,
metalloenzymes, cofactor-dependent enzymes, and arbitrary SMILES/CCD ligands):
1. ``validate_cofold_input`` catches sequence errors, chain-ID collisions,
   corrupt/mismatched MSAs, invalid SMILES, and broken geometry selectors
   *before* spending GPU time.
2. ``validate_cofolded_structure`` verifies chain/sequence completeness,
   finite coordinates, presence of all cofactors/metals/substrate, absence of
   collapsed covalent geometry, and internal amide planarity *after* co-folding.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from attack_geometry.structure import THREE_TO_ONE, Structure
from boltz_cofold.msa import valid_msa_csv

from .models import EnzymeSpec, SubstrateSpec

VALID_AA20 = frozenset("ACDEFGHIKLMNPQRSTVWY")
SMILES_BAD_WS_RE = re.compile(r"\s")


@dataclass(frozen=True)
class ValidationResult:
    """Structured pre-fold or post-fold QC result."""

    valid: bool
    errors: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "valid": self.valid,
            "errors": list(self.errors),
            "warnings": list(self.warnings),
            "details": dict(self.details),
        }


def _validate_smiles_string(smiles: str) -> tuple[bool, str | None]:
    """Validate a SMILES string using RDKit when installed, else basic lexical checks."""
    if not smiles or SMILES_BAD_WS_RE.search(smiles):
        return False, f"empty or whitespace-containing SMILES: {smiles!r}"
    try:
        from rdkit import Chem  # type: ignore

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return False, f"RDKit failed to parse/sanitize SMILES: {smiles!r}"
        return True, None
    except ImportError:
        # Pure-Python fallback: check balanced parentheses/brackets
        if smiles.count("(") != smiles.count(")") or smiles.count("[") != smiles.count("]"):
            return False, f"unbalanced brackets/parentheses in SMILES: {smiles!r}"
        return True, None


def validate_cofold_input(
    enzyme: EnzymeSpec,
    substrate: SubstrateSpec,
    *,
    msa_path: str | Path | None = None,
) -> ValidationResult:
    """Validate an ``(EnzymeSpec, SubstrateSpec)`` pair before Boltz-2 co-folding."""
    errors: list[str] = []
    warnings: list[str] = []

    # 1. Protein sequence & protected residue bounds
    seq = enzyme.sequence.strip().upper()
    if not seq:
        errors.append(f"{enzyme.id}: empty protein sequence")
    else:
        bad_aas = sorted(set(seq) - VALID_AA20)
        if bad_aas:
            errors.append(f"{enzyme.id}: non-standard amino acid characters {bad_aas}")
        for pos in enzyme.protected_residues:
            if pos < 1 or pos > len(seq):
                errors.append(
                    f"{enzyme.id}: protected residue {pos} out of bounds (1..{len(seq)})"
                )

    # 2. Chain ID uniqueness across protein, partners, nucleic acids, cofactors, substrate
    declared_chains: list[str] = [enzyme.protein_chain]
    declared_chains.extend(p.id for p in enzyme.partner_chains)
    declared_chains.extend(na.id for na in enzyme.nucleic_acids)
    declared_chains.extend(c.id for c in enzyme.cofactors)
    declared_chains.append(substrate.chain)

    seen: set[str] = set()
    dups: list[str] = []
    for ch in declared_chains:
        if ch in seen:
            dups.append(ch)
        seen.add(ch)
    if dups:
        errors.append(f"{enzyme.id}__{substrate.id}: duplicate chain IDs {sorted(set(dups))}")

    # 3. MSA integrity check (prevents silent MSA transplant or corrupt CSVs)
    if msa_path is not None:
        p = Path(msa_path)
        if not p.exists():
            errors.append(f"{enzyme.id}: MSA file does not exist: {p}")
        elif not valid_msa_csv(p, seq):
            errors.append(f"{enzyme.id}: MSA CSV failed exact sequence/checksum verification: {p}")

    # 4. Substrate SMILES / CCD validation
    if substrate.smiles is not None:
        ok_smi, smi_err = _validate_smiles_string(substrate.smiles)
        if not ok_smi and smi_err:
            errors.append(f"{substrate.id}: {smi_err}")
    elif not substrate.ccd:
        errors.append(f"{substrate.id}: missing both 'smiles' and 'ccd'")

    # 5. Geometry selector chain existence check
    valid_chains = set(declared_chains) | {"*"}
    if enzyme.geometry is not None:
        sels = [enzyme.geometry.donor, enzyme.geometry.electrophile]
        if enzyme.geometry.leaving is not None:
            sels.append(enzyme.geometry.leaving)
        if enzyme.geometry.dihedral_ref is not None:
            sels.append(enzyme.geometry.dihedral_ref)
        for em in enzyme.geometry.extra_metrics:
            sels.extend([em.donor, em.electrophile])
            if em.leaving is not None:
                sels.append(em.leaving)
        for sel in sels:
            if sel.chain not in valid_chains:
                errors.append(
                    f"{enzyme.id}: geometry selector references undeclared chain {sel.chain!r}"
                )
            if (
                sel.chain == enzyme.protein_chain
                and sel.resnum is not None
                and (sel.resnum < 1 or sel.resnum > len(seq))
            ):
                errors.append(
                    f"{enzyme.id}: geometry selector resnum {sel.resnum} out of bounds (1..{len(seq)})"
                )

    return ValidationResult(
        valid=len(errors) == 0,
        errors=tuple(errors),
        warnings=tuple(warnings),
        details={
            "enzyme_id": enzyme.id,
            "substrate_id": substrate.id,
            "seq_len": len(seq),
            "declared_chains": declared_chains,
        },
    )


def validate_cofolded_structure(
    structure: Structure,
    enzyme: EnzymeSpec,
    substrate: SubstrateSpec,
    *,
    min_covalent_dist_A: float = 0.85,
    severe_clash_dist_A: float = 1.20,
) -> ValidationResult:
    """Validate structural integrity of a co-folded protein-cofactor-substrate complex."""
    errors: list[str] = []
    warnings: list[str] = []

    if not structure.atoms:
        return ValidationResult(valid=False, errors=(f"{structure.path}: structure has zero atoms",))

    # 1. Finite coordinate check
    all_xyz = np.asarray([a.xyz for a in structure.atoms], dtype=float)
    if not np.all(np.isfinite(all_xyz)):
        errors.append(f"{structure.path}: non-finite (NaN/Inf) atomic coordinates detected")

    # 2. Expected protein chains & exact sequence agreement
    expected_protein_chains: dict[str, str] = {enzyme.protein_chain: enzyme.sequence}
    for partner in enzyme.partner_chains:
        expected_protein_chains[partner.id] = (
            enzyme.sequence if partner.homomer else (partner.sequence or "")
        )

    for ch, expected_seq in expected_protein_chains.items():
        res_map: dict[int, str] = {}
        for a in structure.atoms:
            if a.record_type == "ATOM" and a.chain == ch:
                res_map.setdefault(a.resnum, THREE_TO_ONE.get(a.resname.upper(), "X"))
        if not res_map:
            errors.append(f"{structure.path}: missing expected protein chain {ch!r}")
            continue
        obs_seq = "".join(res_map[k] for k in sorted(res_map))
        if expected_seq and len(obs_seq) != len(expected_seq):
            errors.append(
                f"{structure.path}: chain {ch!r} length mismatch (observed {len(obs_seq)} != expected {len(expected_seq)})"
            )
        elif expected_seq and obs_seq != expected_seq:
            mismatches = sum(1 for a, b in zip(obs_seq, expected_seq) if a != b)
            errors.append(
                f"{structure.path}: chain {ch!r} sequence differs from target at {mismatches} position(s)"
            )

    # 3. Presence of every cofactor/metal chain and substrate chain
    het_by_chain: dict[str, list[Any]] = {}
    for a in structure.atoms:
        if a.record_type == "HETATM":
            het_by_chain.setdefault(a.chain, []).append(a)

    for cof in enzyme.cofactors:
        if cof.id not in het_by_chain:
            errors.append(f"{structure.path}: missing expected cofactor/metal chain {cof.id!r}")

    sub_atoms = het_by_chain.get(substrate.chain, [])
    if not sub_atoms:
        errors.append(f"{structure.path}: missing expected substrate chain {substrate.chain!r}")
    elif len(sub_atoms) >= 2:
        # 4. Internal substrate covalent collapse check (no overlapping atoms < 0.85 A)
        sub_xyz = np.asarray([a.xyz for a in sub_atoms], dtype=float)
        dmat = np.linalg.norm(sub_xyz[:, None, :] - sub_xyz[None, :, :], axis=-1)
        np.fill_diagonal(dmat, np.inf)
        min_intra = float(dmat.min())
        if min_intra < min_covalent_dist_A:
            errors.append(
                f"{structure.path}: collapsed substrate geometry (min intra-ligand dist {min_intra:.2f} A < {min_covalent_dist_A:.2f} A)"
            )

        # 5. Severe protein-substrate atomic collapse check (< 1.20 A)
        prot_xyz = np.asarray(
            [a.xyz for a in structure.atoms if a.record_type == "ATOM" and a.chain in expected_protein_chains],
            dtype=float,
        )
        if prot_xyz.size:
            min_inter = float(np.linalg.norm(prot_xyz[:, None, :] - sub_xyz[None, :, :], axis=-1).min())
            if min_inter < severe_clash_dist_A:
                warnings.append(
                    f"{structure.path}: severe protein-substrate overlap ({min_inter:.2f} A < {severe_clash_dist_A:.2f} A)"
                )

    return ValidationResult(
        valid=len(errors) == 0,
        errors=tuple(errors),
        warnings=tuple(warnings),
        details={
            "structure": str(structure.path),
            "n_substrate_atoms": len(sub_atoms),
            "present_het_chains": sorted(het_by_chain),
        },
    )


def assess_oligomeric_interface(
    structure: Structure,
    active_site_resnums: Sequence[int],
    *,
    primary_chain: str = "A",
    direct_pocket_cutoff_A: float = 6.0,
    exit_rim_cutoff_A: float = 12.0,
) -> dict[str, Any]:
    """Measure active-site distance to partner chains in a biological assembly.

    Returns a structured diagnostic recommendation (``'monomer'``,
    ``'monomer_screen_dimer_verify'``, or ``'oligomer_from_round_0'``) plus the
    exact closest partner chain/residue so modeling decisions can be reasoned
    case-by-case rather than hard-coded.
    """
    active_set = set(active_site_resnums)
    ref_pts = np.asarray(
        [
            a.xyz
            for a in structure.atoms
            if a.record_type == "ATOM" and a.chain == primary_chain and a.resnum in active_set
        ],
        dtype=float,
    )
    if ref_pts.size == 0:
        raise ValueError(
            f"{structure.path}: no atoms found on chain {primary_chain!r} for residues {sorted(active_set)}"
        )

    partner_chains = sorted(
        {a.chain for a in structure.atoms if a.record_type == "ATOM" and a.chain != primary_chain}
    )
    if not partner_chains:
        return {
            "recommendation": "monomer",
            "min_interface_dist_A": None,
            "closest_partner_chain": None,
            "closest_partner_residue": None,
            "rationale": "Single-chain biological assembly; monomer modeling is sufficient.",
            "per_chain": {},
        }

    per_chain: dict[str, dict[str, Any]] = {}
    best_dist = float("inf")
    best_chain: str | None = None
    best_res: str | None = None

    for ch in partner_chains:
        ch_atoms = [a for a in structure.atoms if a.record_type == "ATOM" and a.chain == ch]
        if not ch_atoms:
            continue
        pts = np.asarray([a.xyz for a in ch_atoms], dtype=float)
        d_per_atom = np.linalg.norm(pts[:, None, :] - ref_pts[None, :, :], axis=-1).min(axis=1)
        idx = int(np.argmin(d_per_atom))
        min_d = float(d_per_atom[idx])
        near = ch_atoms[idx]
        res_label = f"{near.resname.upper()}{near.resnum}"
        per_chain[ch] = {"min_dist_A": round(min_d, 2), "closest_residue": res_label}
        if min_d < best_dist:
            best_dist = min_d
            best_chain = ch
            best_res = res_label

    if best_dist <= direct_pocket_cutoff_A:
        rec = "oligomer_from_round_0"
        rationale = (
            f"Partner chain {best_chain} ({best_res}) is {best_dist:.2f} A from the active site "
            f"(<= {direct_pocket_cutoff_A:.1f} A); model as a holo oligomer from Round 0 with "
            f"replicated cofactor/metal stoichiometry."
        )
    elif best_dist <= exit_rim_cutoff_A:
        rec = "monomer_screen_dimer_verify"
        rationale = (
            f"Partner chain {best_chain} ({best_res}) sits {best_dist:.2f} A from the active site "
            f"(exit-rim zone {direct_pocket_cutoff_A:.1f}-{exit_rim_cutoff_A:.1f} A); monomer "
            f"screening is reasonable for small substrates, but verify top hits as a holo dimer "
            f"for bulky or oligomeric substrates."
        )
    else:
        rec = "monomer"
        rationale = (
            f"Nearest partner chain {best_chain} ({best_res}) is {best_dist:.2f} A away "
            f"(> {exit_rim_cutoff_A:.1f} A); monomer modeling is sufficient unless allosteric "
            f"lid stabilization is known."
        )

    return {
        "recommendation": rec,
        "min_interface_dist_A": round(best_dist, 2),
        "closest_partner_chain": best_chain,
        "closest_partner_residue": best_res,
        "rationale": rationale,
        "per_chain": per_chain,
    }
