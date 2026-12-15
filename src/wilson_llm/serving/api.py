"""API FastAPI du projet Wilson.

Responsabilité unique : exposer la couche d'orchestration par HTTP. Le parsing
des données, la normalisation, la construction des preuves et le LLM restent
dans leurs modules métier respectifs.
"""
from __future__ import annotations

import logging
from functools import lru_cache
from typing import Any

from fastapi import FastAPI, HTTPException
from fastapi.responses import StreamingResponse
from pydantic import BaseModel, Field

from wilson_llm.config import get_settings
from wilson_llm.domain import EvidenceItem
from wilson_llm.generation.citations import validate_citations
from wilson_llm.ingestion.uniprot_domains import UniprotDomainFetchError
from wilson_llm.orchestration.pipeline_state import WilsonPipelineState, build_pipeline_state
from wilson_llm.orchestration.synthesis import (
    fetch_functional_domains,
    fetch_literature_for_variant,
    generate_answer_stream,
    generate_synthesis_stream,
)
from wilson_llm.orchestration.variant_resolution import list_variant_summaries, resolve_variant
from wilson_llm.serving.api_contracts import serialize_analysis_result, to_jsonable

app = FastAPI(
    title="Wilson ATP7B API",
    version="1.0.0",
    description="Backend déterministe + LLM du portrait biologique ATP7B.",
)


class VariantRequest(BaseModel):
    query: str = Field(min_length=1)


class CitationRequest(BaseModel):
    text: str
    evidence_items: list[dict[str, Any]] = Field(default_factory=list)


class AnswerRequest(BaseModel):
    query: str = Field(min_length=1)
    question: str = Field(min_length=1)
    extra_evidence_items: list[dict[str, Any]] = Field(default_factory=list)


@lru_cache(maxsize=1)
def get_pipeline_state() -> WilsonPipelineState:
    """Construit le corpus une seule fois par processus API."""
    settings = get_settings()
    env = settings.env
    if env.clinvar_corpus_path is None or env.gnomad_path is None:
        raise RuntimeError(
            "WILSON_CLINVAR_CORPUS_PATH et WILSON_GNOMAD_PATH sont obligatoires."
        )
    return build_pipeline_state(
        clinvar_corpus_path=env.clinvar_corpus_path.expanduser(),
        gnomad_path=env.gnomad_path.expanduser(),
        settings=settings,
        consurf_grades_path=env.consurf_grades_path.expanduser() if env.consurf_grades_path else None,
        alphafold_pdb_path=env.alphafold_pdb_path.expanduser() if env.alphafold_pdb_path else None,
        uniprot_json_path=env.uniprot_json_path.expanduser() if env.uniprot_json_path else None,
        electrostatic_dx_path=env.electrostatic_dx_path.expanduser() if env.electrostatic_dx_path else None,
    )


logger = logging.getLogger(__name__)
_functional_annotations: dict[int, list] | None = None


def get_functional_annotations() -> dict[int, list]:
    """
    Charge les annotations fonctionnelles UniProt une seule fois.

    Seul un échec RÉSEAU ou de format (UniprotDomainFetchError) est toléré :
    le portrait s'affiche alors sans annotation, l'échec est journalisé, et
    le résultat vide n'est PAS mémorisé -- la requête suivante réessaie.
    Toute autre exception est une erreur de code et doit remonter.
    """
    global _functional_annotations
    if _functional_annotations is not None:
        return _functional_annotations
    try:
        _functional_annotations = fetch_functional_domains()
    except UniprotDomainFetchError as exc:
        logger.warning("Annotations fonctionnelles UniProt indisponibles : %s", exc)
        return {}
    return _functional_annotations


def _resolve_with_annotations(query: str):
    state = get_pipeline_state()
    preliminary = resolve_variant(state, query)
    if preliminary.error or preliminary.identity is None:
        return preliminary
    position = next(
        (
            annotation.position
            for annotation in preliminary.identity.protein_consequence_annotations
            if annotation.position is not None
        ),
        None,
    )
    annotations = get_functional_annotations().get(position, []) if position is not None else []
    return resolve_variant(state, query, functional_annotations=annotations)


@app.get("/health")
def health() -> dict[str, str]:
    return {"status": "ok"}


@app.get("/info")
def info() -> dict[str, str]:
    state = get_pipeline_state()
    return {
        "provider_name": state.provider_name,
        "model_name": state.model_name,
    }


@app.get("/variants")
def variants() -> list[dict[str, Any]]:
    return [to_jsonable(row) for row in list_variant_summaries(get_pipeline_state())]


@app.post("/resolve")
def resolve(request: VariantRequest) -> dict[str, Any]:
    result = _resolve_with_annotations(request.query.strip())
    return serialize_analysis_result(result)


@app.post("/literature")
def literature(request: VariantRequest) -> list[dict[str, Any]]:
    result = _resolve_with_annotations(request.query.strip())
    if result.error:
        raise HTTPException(status_code=404, detail=result.error)
    try:
        return [to_jsonable(item) for item in fetch_literature_for_variant(result)]
    except Exception as exc:
        raise HTTPException(status_code=502, detail=str(exc)) from exc


@app.post("/citations/validate")
def citations_validate(request: CitationRequest) -> dict[str, Any]:
    items = [EvidenceItem.model_validate(item) for item in request.evidence_items]
    validation = validate_citations(request.text, items)
    return {
        "cited_ids": validation.cited_ids,
        "unknown_ids": validation.unknown_ids,
        "evidence_was_available": validation.evidence_was_available,
    }


@app.post("/synthesis/stream")
def synthesis_stream(request: VariantRequest) -> StreamingResponse:
    result = _resolve_with_annotations(request.query.strip())
    if result.error:
        raise HTTPException(status_code=404, detail=result.error)
    return StreamingResponse(
        generate_synthesis_stream(get_pipeline_state(), result),
        media_type="text/plain; charset=utf-8",
    )


@app.post("/answer/stream")
def answer_stream(request: AnswerRequest) -> StreamingResponse:
    result = _resolve_with_annotations(request.query.strip())
    if result.error:
        raise HTTPException(status_code=404, detail=result.error)
    extras = [EvidenceItem.model_validate(item) for item in request.extra_evidence_items]
    return StreamingResponse(
        generate_answer_stream(
            get_pipeline_state(),
            result,
            request.question.strip(),
            extra_evidence_items=extras,
        ),
        media_type="text/plain; charset=utf-8",
    )
