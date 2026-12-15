"""Sections 4 et 5 du dashboard Wilson : preuves humaines et littérature."""
from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from wilson_llm.domain import BiologicalPortrait, PortraitSection
from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult
from wilson_llm.serving.dashboard_api import WilsonAPIClient
from wilson_llm.serving.dashboard_common import (
    _CLASSIFICATION_UI,
    _CONSEQUENCE_UI,
    _all_source_indices,
    _humanize_citations,
    _render_citation_validation,
    _render_info_bundle,
    _render_source_list,
    _render_source_registry,
    _source_registry,
    _stream_humanized,
)

def _clinical_classification(result: VariantAnalysisResult) -> str:
    raw = None
    if result.evidence and result.evidence.clinvar:
        raw = result.evidence.clinvar.germline_classification
    return _CLASSIFICATION_UI.get(raw, raw) if raw else "Non disponible"


def _render_population_chart(section: PortraitSection) -> None:
    rows = section.population_rows or []
    if not rows:
        frequencies = section.visual_data.get("population_frequencies")
        if isinstance(frequencies, dict):
            rows = []
            for key, value in frequencies.items():
                rows.append(type("_R", (), {"label": key, "allele_count": None, "allele_number": None, "frequency": value, "per_million": value * 1_000_000})())
    if not rows:
        return

    table_rows = []
    chart_rows = []
    for row in rows:
        per_million = row.per_million
        table_rows.append({
            "Population": row.label,
            "Allèles observés (AC)": row.allele_count if row.allele_count is not None else "Non disponible",
            "Allèles analysés (AN)": row.allele_number if row.allele_number is not None else "Non disponible",
            "Fréquence": (f"{row.frequency:.3e}" if row.frequency is not None else "Non disponible"),
            "Allèles par million": (f"{per_million:.3g}" if per_million is not None else "Non disponible"),
        })
        if per_million is not None:
            chart_rows.append({"Population": row.label, "Allèles par million": per_million})

    if chart_rows:
        df = pd.DataFrame(chart_rows)
        chart = alt.Chart(df).mark_bar().encode(
            x=alt.X("Allèles par million:Q", title="Allèles observés par million"),
            y=alt.Y("Population:N", sort="-x", title=None),
            tooltip=["Population:N", alt.Tooltip("Allèles par million:Q", format=".3g")],
        ).properties(height=max(260, len(df) * 28))
        st.altair_chart(chart, use_container_width=True)

    st.caption("Toutes les populations de l'extraction gnomAD sont listées ci-dessous ; une valeur manquante est affichée explicitement plutôt qu'omise.")
    st.dataframe(pd.DataFrame(table_rows), use_container_width=True, hide_index=True)


def _render_human_evidence(
    population: PortraitSection | None,
    clinical: PortraitSection | None,
    portrait: BiologicalPortrait,
    result: VariantAnalysisResult,
) -> None:
    st.markdown("## 4 · Chez l'humain")
    c1, c2 = st.columns([1.15, 0.85])

    with c1:
        st.markdown("### Observation populationnelle")
        if population:
            st.write(population.biological_statement)
            frequencies = population.visual_data.get("population_frequencies")
            if isinstance(frequencies, dict) and frequencies:
                with st.expander("Voir toutes les populations (fréquences et effectifs)"):
                    _render_population_chart(population)
        else:
            st.caption("Données populationnelles non disponibles.")

    with c2:
        st.markdown("### Interprétation clinique actuelle")
        classification = _clinical_classification(result)
        st.markdown(f"**{classification}**")
        if clinical:
            st.write(clinical.biological_statement)
            last = clinical.visual_data.get("last_evaluated")
            if last:
                st.caption(f"Dernière évaluation rapportée : {last}")
            consequence = clinical.visual_data.get("molecular_consequence")
            if consequence:
                if isinstance(consequence, list):
                    consequence_text = " · ".join(_CONSEQUENCE_UI.get(v, v.replace("_", " ")) for v in consequence)
                else:
                    consequence_text = _CONSEQUENCE_UI.get(str(consequence), str(consequence).replace("_", " "))
                st.caption(f"Conséquence annotée : {consequence_text}")

    sections = [s for s in [population, clinical] if s is not None]
    actions = st.columns([1, 1, 6])
    with actions[0]:
        _render_info_bundle(sections, "human")
    with actions[1]:
        _render_source_list(portrait, _all_source_indices(sections), key_prefix="human")


# ---------------------------------------------------------------------------
# 5 — Littérature : application concrète = observations récupérées, pas liste de PMID
# ---------------------------------------------------------------------------

def _render_literature_application(
    literature: PortraitSection | None,
    portrait: BiologicalPortrait,
    result: VariantAnalysisResult,
    client: WilsonAPIClient,
) -> None:
    st.markdown("## 5 · Ce qui a été publié")
    if literature is None:
        st.caption("Aucune référence documentaire reliée à ce variant dans les annotations actuellement chargées.")
        return

    st.write(literature.biological_statement)
    total = literature.visual_data.get("total_refs")
    experimental = literature.visual_data.get("experimental_refs")
    if total is not None:
        detail = f"{int(total)} référence(s) associée(s)"
        if experimental is not None:
            detail += f" · {int(experimental)} annotation(s) reliée(s) à un code de preuve expérimentale"
        st.caption(detail)

    fetch_key = f"literature_{result.query}"
    loaded = st.session_state.get(fetch_key, [])

    c1, c2, c3 = st.columns([1.3, 1.5, 5])
    with c1:
        if st.button("Charger les résumés", key=f"fetch_lit_{result.query}"):
            with st.spinner("Récupération des résumés PubMed…"):
                try:
                    st.session_state[fetch_key] = client.fetch_literature(result.query)
                except Exception as exc:
                    st.session_state[fetch_key] = []
                    st.error(f"Récupération impossible : {exc}")
            loaded = st.session_state.get(fetch_key, [])
    with c2:
        _render_info_bundle([literature], "literature")
    with c3:
        _render_source_list(portrait, literature.source_indices, key_prefix="literature")

    if not loaded:
        st.caption("Les publications ne sont interprétées qu'après chargement explicite de leurs résumés.")
        return

    st.caption(f"{len(loaded)} résumé(s) chargé(s). Ils peuvent maintenant servir de preuves documentaires au LLM.")

    summary_key = f"literature_summary_{result.query}"
    if st.button("Extraire les observations utiles au portrait", key=f"lit_summary_btn_{result.query}"):
        registry = _source_registry(portrait, list(loaded))
        placeholder = st.empty()
        question = (
            "À partir uniquement des résumés PubMed chargés, résume ce qui est réellement observé pour ce variant. "
            "Sépare : observations cliniques humaines, résultats expérimentaux directs, et contexte général. "
            "N'attribue jamais à cette substitution une observation faite sur un autre variant. "
            "Si aucune donnée spécifique à cette substitution n'est présente, dis-le explicitement."
        )
        try:
            raw = _stream_humanized(
                client.stream_answer(
                    result.query,
                    question,
                    extra_evidence_items=list(loaded),
                ),
                registry,
                placeholder,
            )
        except Exception as exc:
            placeholder.empty()
            st.error(f"Synthèse documentaire impossible : {exc}")
        else:
            validation = client.validate_citations(raw, result.evidence_items + list(loaded))
            st.session_state[summary_key] = (raw, validation)
            _render_source_registry(registry, validation.cited_ids, key_prefix=f"lit_obs_{result.query}")
            _render_citation_validation(validation)

    if summary_key in st.session_state:
        raw, validation = st.session_state[summary_key]
        registry = _source_registry(portrait, list(loaded))
        with st.container(border=True):
            st.markdown("**Observations extraites des résumés chargés**")
            st.markdown(_humanize_citations(raw, registry))
            _render_source_registry(registry, validation.cited_ids, key_prefix=f"lit_saved_{result.query}")

    with st.expander("Consulter les résumés chargés"):
        for item in loaded:
            value = item.value if isinstance(item.value, dict) else {}
            title = value.get("title") or item.provenance.source_record_id
            st.markdown(f"**{title}**")
            meta = [v for v in [value.get("first_author"), value.get("journal"), value.get("publication_year")] if v]
            if meta:
                st.caption(" · ".join(map(str, meta)))
            if value.get("abstract_text"):
                st.write(value["abstract_text"])
            st.divider()
