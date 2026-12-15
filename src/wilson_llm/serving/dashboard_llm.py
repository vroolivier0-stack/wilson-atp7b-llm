"""Espace LLM et traçabilité experte du dashboard Wilson."""
from __future__ import annotations

import streamlit as st

from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult
from wilson_llm.serving.dashboard_api import BackendInfo, WilsonAPIClient
from wilson_llm.serving.dashboard_common import (
    _humanize_citations,
    _render_citation_validation,
    _render_source_registry,
    _source_registry,
    _stream_humanized,
)

def _render_llm_workspace(
    result: VariantAnalysisResult,
    client: WilsonAPIClient,
    backend: BackendInfo,
) -> None:
    if result.portrait is None:
        return

    with st.expander("Assistant LLM — synthétiser ou interroger le portrait"):
        st.caption(
            "Le modèle reçoit le même portrait structuré que l'interface. Les calculs, seuils et traductions "
            "restent déterministes ; le LLM sert uniquement à relier les faits et à explorer les preuves."
        )

        synth_key = (result.query, backend.provider_name, backend.model_name, "v4-api")
        cached_synthesis = st.session_state.synthesis_cache.get(synth_key)

        if cached_synthesis is None:
            if st.button("Générer une synthèse courte", key=f"generate_{result.query}"):
                registry = _source_registry(result.portrait)
                placeholder = st.empty()
                try:
                    raw_text = _stream_humanized(
                        client.stream_synthesis(result.query),
                        registry,
                        placeholder,
                    )
                except Exception as exc:
                    placeholder.empty()
                    st.error(f"Génération impossible : {exc}")
                else:
                    validation = client.validate_citations(raw_text, result.evidence_items)
                    st.session_state.synthesis_cache[synth_key] = (raw_text, validation)
                    _render_source_registry(registry, validation.cited_ids, key_prefix=f"synth_{result.query}")
                    _render_citation_validation(validation)
        else:
            registry = _source_registry(result.portrait)
            cached_text, cached_validation = cached_synthesis
            with st.container(border=True):
                st.markdown(_humanize_citations(cached_text, registry))
                _render_source_registry(
                    registry,
                    cached_validation.cited_ids,
                    key_prefix=f"synth_saved_{result.query}",
                )

        st.divider()
        literature_items = st.session_state.get(f"literature_{result.query}", [])
        history_key = f"qa_history_{result.query}"
        if history_key not in st.session_state:
            st.session_state[history_key] = []

        question = st.text_input(
            "Question sur ce variant",
            key=f"question_{result.query}",
            placeholder="Ex. Quelles conclusions reposent sur des observations humaines plutôt que sur des prédictions ?",
        )
        if st.button("Interroger", key=f"ask_{result.query}") and question.strip():
            registry = _source_registry(result.portrait, list(literature_items))
            combined_items = result.evidence_items + list(literature_items)
            placeholder = st.empty()
            try:
                raw_answer = _stream_humanized(
                    client.stream_answer(
                        result.query,
                        question.strip(),
                        extra_evidence_items=list(literature_items),
                    ),
                    registry,
                    placeholder,
                )
            except Exception as exc:
                placeholder.empty()
                st.error(f"Réponse impossible : {exc}")
            else:
                validation = client.validate_citations(raw_answer, combined_items)
                st.session_state[history_key].append((question.strip(), raw_answer, validation, list(literature_items)))
                _render_source_registry(registry, validation.cited_ids, key_prefix=f"qa_live_{result.query}")
                _render_citation_validation(validation)

        for idx, (question_text, raw_answer, validation, extra_items) in enumerate(st.session_state[history_key]):
            with st.container(border=True):
                st.markdown(f"**{question_text}**")
                registry = _source_registry(result.portrait, extra_items)
                st.markdown(_humanize_citations(raw_answer, registry))
                _render_source_registry(registry, validation.cited_ids, key_prefix=f"qa_saved_{result.query}_{idx}")


# ---------------------------------------------------------------------------
# Traçabilité : présente, mais hors du portrait médical/biochimique
# ---------------------------------------------------------------------------

def _render_expert_trace(result: VariantAnalysisResult) -> None:
    with st.expander("Méthodes, valeurs brutes et traçabilité scientifique"):
        st.caption("Niveau expert : utile pour vérifier une méthode ou auditer le pipeline, pas nécessaire pour lire le portrait.")
        if result.portrait and result.portrait.missing_dimensions:
            st.markdown("**Dimensions non couvertes**")
            for item in result.portrait.missing_dimensions:
                st.write(f"• {item}")
            st.divider()

        if result.evidence:
            if result.evidence.clinvar:
                with st.expander("ClinVar — données brutes"):
                    st.json(result.evidence.clinvar.model_dump(mode="json"))
            if result.evidence.gnomad:
                with st.expander("gnomAD — données brutes"):
                    st.json(result.evidence.gnomad.model_dump(mode="json"))
            if result.evidence.uniprot_curated:
                with st.expander("UniProt — données brutes"):
                    st.json(result.evidence.uniprot_curated.model_dump(mode="json"))
            if result.evidence.physicochemistry:
                with st.expander("Physico-chimie — données brutes"):
                    st.json(result.evidence.physicochemistry.model_dump(mode="json"))
        if result.residue_context:
            with st.expander("Contexte du résidu — données brutes"):
                st.json(result.residue_context.model_dump(mode="json"))
