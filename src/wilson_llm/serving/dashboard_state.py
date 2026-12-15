"""État léger et navigation du dashboard Wilson côté client HTTP."""
from __future__ import annotations

import streamlit as st

from wilson_llm.serving.dashboard_api import BackendInfo, WilsonAPIClient, WilsonAPIError
from wilson_llm.serving.dashboard_common import _CLASSIFICATION_UI


@st.cache_resource(show_spinner=False)
def _load_api_client() -> WilsonAPIClient:
    client = WilsonAPIClient()
    if not client.health():
        st.error(
            "API Wilson inaccessible. Vérifie que le service FastAPI est démarré "
            "et que WILSON_API_BASE_URL pointe vers la bonne adresse."
        )
        st.stop()
    return client


@st.cache_data(show_spinner=False)
def _load_backend_info(_client: WilsonAPIClient) -> BackendInfo:
    try:
        return _client.info()
    except WilsonAPIError as exc:
        st.error(str(exc))
        st.stop()


@st.cache_data(show_spinner=False)
def _load_variant_summaries(_client: WilsonAPIClient) -> list[dict]:
    try:
        return _client.list_variants()
    except WilsonAPIError as exc:
        st.error(str(exc))
        st.stop()


def _variant_options_by_category(client: WilsonAPIClient) -> dict[str, dict[str, str]]:
    """{classification_lisible: {label: variation_id}} -- choix en 2 temps."""
    grouped: dict[str, dict[str, str]] = {}
    for row in _load_variant_summaries(client):
        variation_id = row.get("variation_id")
        if not variation_id:
            continue
        raw_classification = row.get("classification")
        classification = (
            _CLASSIFICATION_UI.get(raw_classification, raw_classification)
            if raw_classification else "Classification non disponible"
        )
        label = row.get("hgvs_p") or f"VariationID {variation_id}"
        grouped.setdefault(classification, {})[label] = variation_id
    return grouped


_CLASSIFICATION_CONSENSUS_NOTE = {
    "Pathogène": "Consensus : tous les soumetteurs classent ce variant comme pathogène.",
    "Probablement pathogène": "Consensus : tous les soumetteurs classent ce variant comme probablement pathogène.",
    "Pathogène / probablement pathogène": (
        "Consensus partiel : les soumetteurs sont partagés entre \"pathogène\" et "
        "\"probablement pathogène\" -- ClinVar fusionne les deux avis dans cette étiquette."
    ),
}


def _render_navigation(client: WilsonAPIClient, backend: BackendInfo) -> str | None:
    grouped = _variant_options_by_category(client)
    total = sum(len(variants) for variants in grouped.values())
    chosen = None
    with st.sidebar:
        st.markdown("### Variant ATP7B")
        category = st.selectbox(
            "Classification clinique",
            options=["—"] + sorted(grouped.keys()),
            index=0,
        )
        if category != "—":
            note = _CLASSIFICATION_CONSENSUS_NOTE.get(category)
            if note:
                st.caption(note)
            variant_labels = sorted(grouped[category].keys())
            chosen = st.selectbox(
                "Variant",
                options=["—"] + variant_labels,
                index=0,
                help="La liste est recherchable au clavier.",
            )
        direct = st.text_input(
            "Ou saisir un identifiant",
            placeholder="555609 · rs1394999756 · p.Gly711Trp",
        )
        open_clicked = st.button("Ouvrir", use_container_width=True)

        with st.expander("Corpus curé"):
            st.caption(f"{total} variants résolus côté API.")
            st.caption("La page principale est consacrée au portrait du mutant.")

        st.divider()
        st.caption(f"LLM local : {backend.model_name}")
        st.caption("Backend : FastAPI · interface : Streamlit")
        st.caption("Outil d'exploration de preuves · pas un dispositif médical")

    if open_clicked and direct.strip():
        return direct.strip()
    if chosen and chosen != "—":
        return grouped[category][chosen]
    return None
