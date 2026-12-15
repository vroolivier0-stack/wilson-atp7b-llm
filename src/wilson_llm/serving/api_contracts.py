"""Contrats JSON partagés entre FastAPI et le client Streamlit Wilson.

Ce module ne contient aucune logique métier : il sérialise/désérialise les
objets du domaine pour leur transport HTTP entre le backend et le dashboard.
"""
from __future__ import annotations

from dataclasses import asdict, is_dataclass
from typing import Any

from pydantic import BaseModel

from wilson_llm.domain import (
    BiologicalPortrait,
    EvidenceItem,
    ResidueContext,
    VariantEvidence,
    VariantIdentity,
)
from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult


def to_jsonable(value: Any) -> Any:
    """Convertit récursivement dataclasses/Pydantic en structures JSON."""
    if isinstance(value, BaseModel):
        return value.model_dump(mode="json")
    if is_dataclass(value):
        return {key: to_jsonable(item) for key, item in asdict(value).items()}
    if isinstance(value, dict):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_jsonable(item) for item in value]
    return value


def serialize_analysis_result(result: VariantAnalysisResult) -> dict[str, Any]:
    """Sérialise le résultat déterministe d'une analyse de variant."""
    return {
        "query": result.query,
        "identity": to_jsonable(result.identity),
        "evidence": to_jsonable(result.evidence),
        "evidence_items": to_jsonable(result.evidence_items),
        "insilico_scores": result.insilico_scores,
        "conservation_scores": result.conservation_scores,
        "structure_scores": result.structure_scores,
        "residue_context": to_jsonable(result.residue_context),
        "rarity_display": result.rarity_display,
        "portrait": to_jsonable(result.portrait),
        "error": result.error,
    }


def deserialize_analysis_result(payload: dict[str, Any]) -> VariantAnalysisResult:
    """Reconstruit les contrats du domaine côté dashboard depuis le JSON API."""
    return VariantAnalysisResult(
        query=payload["query"],
        identity=(VariantIdentity.model_validate(payload["identity"]) if payload.get("identity") else None),
        evidence=(VariantEvidence.model_validate(payload["evidence"]) if payload.get("evidence") else None),
        evidence_items=[EvidenceItem.model_validate(item) for item in payload.get("evidence_items", [])],
        insilico_scores=payload.get("insilico_scores", {}),
        conservation_scores=payload.get("conservation_scores", {}),
        structure_scores=payload.get("structure_scores", {}),
        residue_context=(ResidueContext.model_validate(payload["residue_context"]) if payload.get("residue_context") else None),
        rarity_display=payload.get("rarity_display"),
        portrait=(BiologicalPortrait.model_validate(payload["portrait"]) if payload.get("portrait") else None),
        synthesis=None,
        error=payload.get("error"),
    )
