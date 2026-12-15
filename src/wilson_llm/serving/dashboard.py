"""Dashboard V3 — portrait intégré d'un mutant ATP7B.

Point d'entrée Streamlit. Le fichier orchestre les sections spécialisées ;
la logique de rendu détaillée vit dans les modules ``dashboard_*`` voisins.
"""
from __future__ import annotations

import streamlit as st

from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult
from wilson_llm.serving.dashboard_api import BackendInfo, WilsonAPIClient, WilsonAPIError
from wilson_llm.serving.dashboard_biology import (
    _identity_parts,
    _render_biochemical_portrait,
    _render_functional_consequences,
    _render_identity,
    _render_protein_context,
)
from wilson_llm.serving.dashboard_common import _section_map
from wilson_llm.serving.dashboard_evidence import _render_human_evidence, _render_literature_application
from wilson_llm.serving.dashboard_llm import _render_expert_trace, _render_llm_workspace
from wilson_llm.serving.dashboard_state import (
    _load_api_client,
    _load_backend_info,
    _render_navigation,
)

def _render_portrait(result: VariantAnalysisResult, client: WilsonAPIClient, backend: BackendInfo) -> None:
    portrait = result.portrait
    if portrait is None:
        st.error("Le portrait biologique n'a pas pu être construit pour ce variant.")
        return

    sections = _section_map(portrait)
    _, _, position = _identity_parts(result)

    _render_identity(result)
    st.divider()

    _render_biochemical_portrait(sections.get("physicochemistry"), portrait)
    st.divider()

    _render_protein_context(
        sections.get("localization"),
        sections.get("conservation"),
        sections.get("structure"),
        portrait,
        position,
    )
    st.divider()

    _render_functional_consequences(
        sections.get("protein_prediction"),
        sections.get("splicing"),
        portrait,
    )
    st.divider()

    _render_human_evidence(
        sections.get("population"),
        sections.get("clinical"),
        portrait,
        result,
    )
    st.divider()

    _render_literature_application(
        sections.get("literature"),
        portrait,
        result,
        client,
    )

    st.divider()
    _render_llm_workspace(result, client, backend)
    _render_expert_trace(result)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def _inject_css() -> None:
    st.markdown(
        """
        <style>
        .block-container {padding-top: 3.5rem; padding-bottom: 4rem; max-width: 1180px;}
        .eyebrow {font-size: 0.75rem; letter-spacing: 0.12em; font-weight: 700; opacity: 0.60; margin-bottom: 0.15rem;}
        .property-box {border: 1px solid rgba(128,128,128,.22); border-radius: 10px; padding: .7rem .8rem; margin: .35rem 0; min-height: 72px;}
        .property-label {font-size: .82rem; opacity: .68; margin-bottom: .22rem;}
        .property-value {font-size: 1.05rem; font-weight: 650; line-height: 1.25;}
        div[data-testid="stExpander"] details {border-radius: 10px;}
        div[data-testid="stMetric"] {background: transparent;}
        h2 {margin-top: 1.25rem !important;}
        </style>
        """,
        unsafe_allow_html=True,
    )


def main() -> None:
    st.set_page_config(
        page_title="ATP7B — portrait du mutant",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    _inject_css()

    client = _load_api_client()
    backend = _load_backend_info(client)
    if "synthesis_cache" not in st.session_state:
        st.session_state.synthesis_cache = {}
    if "current_query" not in st.session_state:
        st.session_state.current_query = None

    navigation_query = _render_navigation(client, backend)
    if navigation_query:
        st.session_state.current_query = navigation_query

    query = st.session_state.current_query
    if not query:
        st.title("ATP7B — portrait biologique des variants")
        st.write(
            "Choisis un variant dans la barre latérale. La fiche relie transformation biochimique, "
            "position dans ATP7B, contexte protéique, conséquences prédites, observations humaines "
            "et données publiées dans une seule continuité."
        )
        return

    try:
        result = client.resolve_variant(query)
    except WilsonAPIError as exc:
        st.error(str(exc))
        return
    if result.error:
        st.warning(result.error)
        return

    _render_portrait(result, client, backend)


if __name__ == "__main__":
    main()
