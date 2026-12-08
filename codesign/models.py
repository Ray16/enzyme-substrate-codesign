"""Data models and serialization contracts for iterative enzyme-substrate co-design.

These dataclasses define the stable JSON/YAML interface between:
1. This structural modeling & enzyme design toolkit (Boltz-2 co-folding,
   catalytic geometry, active-site contact analysis, and mutagenesis), and
2. External small-molecule / substrate generation repositories that propose
   modified substrates across iterative co-design rounds.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

from attack_geometry.config import (
    GeometryConfig,
    LigandSpec,
    NucleicAcidSpec,
    PartnerChainSpec,
    ThresholdConfig,
)
from attack_geometry.mechanisms import get_mechanism, merge_mechanism_thresholds

SCHEMA_VERSION = "codesign_v1"


@dataclass(frozen=True)
class SubstrateSpec:
    """Specification of a candidate substrate (small molecule or oligomer)."""

    id: str
    smiles: str | None = None
    ccd: str | None = None
    chain: str = "S"
    reactive_group: str | None = None
    distal_groups: tuple[str, ...] = ()
    parent_id: str | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if bool(self.smiles) == bool(self.ccd):
            raise ValueError(
                f"SubstrateSpec {self.id!r} must define exactly one of 'smiles' or 'ccd'"
            )

    def to_ligand_spec(self) -> LigandSpec:
        return LigandSpec(id=self.chain, smiles=self.smiles, ccd=self.ccd)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "SubstrateSpec":
        return cls(
            id=str(data["id"]),
            smiles=str(data["smiles"]) if data.get("smiles") else None,
            ccd=str(data["ccd"]) if data.get("ccd") else None,
            chain=str(data.get("chain", "S")),
            reactive_group=str(data["reactive_group"]) if data.get("reactive_group") else None,
            distal_groups=tuple(str(g) for g in data.get("distal_groups", ())),
            parent_id=str(data["parent_id"]) if data.get("parent_id") else None,
            metadata=dict(data.get("metadata") or {}),
        )

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "id": self.id,
            "chain": self.chain,
        }
        if self.smiles is not None:
            out["smiles"] = self.smiles
        if self.ccd is not None:
            out["ccd"] = self.ccd
        if self.reactive_group is not None:
            out["reactive_group"] = self.reactive_group
        if self.distal_groups:
            out["distal_groups"] = list(self.distal_groups)
        if self.parent_id is not None:
            out["parent_id"] = self.parent_id
        if self.metadata:
            out["metadata"] = dict(self.metadata)
        return out


@dataclass(frozen=True)
class EnzymeSpec:
    """Specification of an enzyme scaffold/variant, cofactors, and catalytic geometry."""

    id: str
    sequence: str
    mechanism: str = "custom"
    protein_chain: str = "A"
    partner_chains: tuple[PartnerChainSpec, ...] = ()
    nucleic_acids: tuple[NucleicAcidSpec, ...] = ()
    protein_modifications: tuple[dict[str, Any], ...] = ()
    constraints: tuple[dict[str, Any], ...] = ()
    cofactors: tuple[LigandSpec, ...] = ()
    geometry: GeometryConfig | None = None
    thresholds: ThresholdConfig = field(default_factory=ThresholdConfig)
    target_angle_deg: float | None = None
    protected_residues: tuple[int, ...] = ()
    parent_id: str | None = None
    mutations: tuple[str, ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "EnzymeSpec":
        mech = get_mechanism(data.get("mechanism"))
        cofactors = tuple(LigandSpec.from_dict(x) for x in data.get("cofactors", ()))
        partners = tuple(PartnerChainSpec.from_dict(x) for x in data.get("partner_chains", ()))
        nas = tuple(NucleicAcidSpec.from_dict(x) for x in data.get("nucleic_acids", ()))
        mods = tuple(dict(x) for x in data.get("protein_modifications", ()))
        constraints = tuple(dict(x) for x in data.get("constraints", ()))
        geometry = GeometryConfig.from_dict(data["geometry"]) if data.get("geometry") else None
        thresholds = merge_mechanism_thresholds(mech, data.get("thresholds"))
        target_angle = (
            float(data["target_angle_deg"])
            if data.get("target_angle_deg") is not None
            else mech.target_angle_deg
        )
        protected = tuple(int(r) for r in data.get("protected_residues", ()))
        mutations = tuple(str(m) for m in data.get("mutations", ()))
        return cls(
            id=str(data["id"]),
            sequence=str(data["sequence"]).strip().upper(),
            mechanism=mech.name,
            protein_chain=str(data.get("protein_chain", "A")),
            partner_chains=partners,
            nucleic_acids=nas,
            protein_modifications=mods,
            constraints=constraints,
            cofactors=cofactors,
            geometry=geometry,
            thresholds=thresholds,
            target_angle_deg=target_angle,
            protected_residues=protected,
            parent_id=str(data["parent_id"]) if data.get("parent_id") else None,
            mutations=mutations,
            metadata=dict(data.get("metadata") or {}),
        )

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "id": self.id,
            "sequence": self.sequence,
            "mechanism": self.mechanism,
            "protein_chain": self.protein_chain,
            "cofactors": [
                {"id": c.id, **({"smiles": c.smiles} if c.smiles else {"ccd": c.ccd})}
                for c in self.cofactors
            ],
            "thresholds": asdict(self.thresholds),
            "target_angle_deg": self.target_angle_deg,
            "protected_residues": list(self.protected_residues),
        }
        if self.geometry is not None:
            out["geometry"] = self.geometry.to_dict()
        if self.parent_id is not None:
            out["parent_id"] = self.parent_id
        if self.mutations:
            out["mutations"] = list(self.mutations)
        if self.metadata:
            out["metadata"] = dict(self.metadata)
        return out


@dataclass(frozen=True)
class FunctionalGroupContact:
    """Role-annotated contact summary for one functional group on the substrate."""

    group_index: int
    kind: str
    charge: int
    role: str  # "reactive_head" | "linker" | "distal_tail"
    atom_names: tuple[str, ...]
    dist_to_catalytic_A: float | None
    has_salt_bridge: bool
    has_hbond: bool
    has_backbone_hbond: bool
    has_metal: bool
    has_hydrophobic: bool
    satisfied: bool
    contacting_residues: tuple[str, ...] = ()
    nearest_anchor_candidates: tuple[dict[str, Any], ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "group_index": self.group_index,
            "kind": self.kind,
            "charge": self.charge,
            "role": self.role,
            "atom_names": list(self.atom_names),
            "dist_to_catalytic_A": (
                round(self.dist_to_catalytic_A, 3)
                if self.dist_to_catalytic_A is not None
                else None
            ),
            "has_salt_bridge": self.has_salt_bridge,
            "has_hbond": self.has_hbond,
            "has_backbone_hbond": self.has_backbone_hbond,
            "has_metal": self.has_metal,
            "has_hydrophobic": self.has_hydrophobic,
            "satisfied": self.satisfied,
            "contacting_residues": list(self.contacting_residues),
            "nearest_anchor_candidates": list(self.nearest_anchor_candidates),
        }


@dataclass(frozen=True)
class DesignSuggestion:
    """Actionable enzyme mutagenesis or substrate modification suggestion."""

    target: str  # "enzyme" | "substrate"
    category: str  # "anchor_polar_group" | "relieve_steric_clash" | "catalytic_preorganization" | ...
    priority: str  # "high" | "medium" | "low"
    rationale: str
    protein_chain: str | None = None
    resnum: int | None = None
    wt_resname: str | None = None
    proposed_aas: tuple[str, ...] = ()
    mutation_codes: tuple[str, ...] = ()
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "target": self.target,
            "category": self.category,
            "priority": self.priority,
            "rationale": self.rationale,
        }
        if self.protein_chain is not None:
            out["protein_chain"] = self.protein_chain
        if self.resnum is not None:
            out["resnum"] = self.resnum
        if self.wt_resname is not None:
            out["wt_resname"] = self.wt_resname
        if self.proposed_aas:
            out["proposed_aas"] = list(self.proposed_aas)
        if self.mutation_codes:
            out["mutation_codes"] = list(self.mutation_codes)
        if self.details:
            out["details"] = dict(self.details)
        return out


@dataclass(frozen=True)
class CompatibilityReport:
    """Full structural compatibility evaluation for one (enzyme, substrate) pair."""

    enzyme_id: str
    substrate_id: str
    pair_id: str
    mechanism: str
    n_poses: int
    overall_score: float
    geometry_score: float
    clash_score: float
    anchoring_score: float
    confidence_score: float | None
    mean_distance_A: float | None
    median_distance_A: float | None
    mean_angle_deg: float | None
    mean_clash_fraction: float
    confidence_metrics: dict[str, float | None]
    functional_groups: tuple[FunctionalGroupContact, ...]
    steric_bottlenecks: tuple[dict[str, Any], ...]
    pass_geometry: bool
    pass_clash: bool
    compatible: bool
    failure_modes: tuple[str, ...]
    suggestions: tuple[DesignSuggestion, ...]
    pose_paths: tuple[str, ...] = ()
    extra_metrics_summary: dict[str, float | None] = field(default_factory=dict)
    continuous_nac: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": SCHEMA_VERSION,
            "enzyme_id": self.enzyme_id,
            "substrate_id": self.substrate_id,
            "pair_id": self.pair_id,
            "mechanism": self.mechanism,
            "n_poses": self.n_poses,
            "overall_score": round(self.overall_score, 4),
            "subscores": {
                "geometry": round(self.geometry_score, 4),
                "clash": round(self.clash_score, 4),
                "anchoring": round(self.anchoring_score, 4),
                "confidence": (
                    round(self.confidence_score, 4)
                    if self.confidence_score is not None
                    else None
                ),
            },
            "geometry": {
                "mean_distance_A": (
                    round(self.mean_distance_A, 4)
                    if self.mean_distance_A is not None
                    else None
                ),
                "median_distance_A": (
                    round(self.median_distance_A, 4)
                    if self.median_distance_A is not None
                    else None
                ),
                "mean_angle_deg": (
                    round(self.mean_angle_deg, 3)
                    if self.mean_angle_deg is not None
                    else None
                ),
                "continuous_nac": (
                    round(self.continuous_nac, 4)
                    if self.continuous_nac is not None
                    else None
                ),
            },
            "mean_clash_fraction": round(self.mean_clash_fraction, 4),
            "extra_metrics_summary": dict(self.extra_metrics_summary),
            "confidence_metrics": dict(self.confidence_metrics),
            "functional_groups": [g.to_dict() for g in self.functional_groups],
            "steric_bottlenecks": list(self.steric_bottlenecks),
            "pass_geometry": self.pass_geometry,
            "pass_clash": self.pass_clash,
            "compatible": self.compatible,
            "failure_modes": list(self.failure_modes),
            "suggestions": [s.to_dict() for s in self.suggestions],
            "pose_paths": list(self.pose_paths),
        }


@dataclass(frozen=True)
class CodesignRoundState:
    """Serializable snapshot of one iterative enzyme-substrate co-design round."""

    round_idx: int
    reports: tuple[CompatibilityReport, ...]
    proposed_enzymes: tuple[EnzymeSpec, ...]
    substrate_feedback: dict[str, Any]
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": SCHEMA_VERSION,
            "round_idx": self.round_idx,
            "n_evaluated_pairs": len(self.reports),
            "n_compatible_pairs": sum(1 for r in self.reports if r.compatible),
            "reports": [r.to_dict() for r in self.reports],
            "proposed_enzymes": [e.to_dict() for e in self.proposed_enzymes],
            "substrate_feedback": dict(self.substrate_feedback),
            "metadata": dict(self.metadata),
        }
