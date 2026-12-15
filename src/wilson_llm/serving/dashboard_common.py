"""Helpers de rendu partagés par le dashboard Wilson.

Ce module contient uniquement les constantes d'affichage, la mise en forme,
la gestion des sources/citations et de petits composants Streamlit réutilisés
par plusieurs sections du portrait.
"""
from __future__ import annotations

import re

import streamlit as st

from wilson_llm.domain import BiologicalPortrait, EvidenceItem, PortraitSection, SourceReference

_PROTEIN_LENGTH = 1465

_AA_FR = {
    "Ala": "Alanine", "Arg": "Arginine", "Asn": "Asparagine", "Asp": "Aspartate",
    "Cys": "Cystéine", "Gln": "Glutamine", "Glu": "Glutamate", "Gly": "Glycine",
    "His": "Histidine", "Ile": "Isoleucine", "Leu": "Leucine", "Lys": "Lysine",
    "Met": "Méthionine", "Phe": "Phénylalanine", "Pro": "Proline", "Ser": "Sérine",
    "Thr": "Thréonine", "Trp": "Tryptophane", "Tyr": "Tyrosine", "Val": "Valine",
}

_CLASSIFICATION_UI = {
    "Pathogenic/Likely pathogenic": "Pathogène / probablement pathogène",
    "Likely pathogenic": "Probablement pathogène",
    "Pathogenic": "Pathogène",
}

_CONSEQUENCE_UI = {
    "missense variant": "Variant faux-sens",
    "intron variant": "Variant intronique",
    "stop gained": "Gain de codon stop",
    "stop_gained": "Gain de codon stop",
    "stop lost": "Perte de codon stop",
    "stop_lost": "Perte de codon stop",
}

_INVALID_REASON_MESSAGES = {
    "fabricated_citations": "Au moins une citation ne correspond à aucune preuve fournie.",
    "missing_citations": "La synthèse ne contient pas les citations internes requises.",
}

def _section_map(portrait: BiologicalPortrait) -> dict[str, PortraitSection]:
    return {section.section_id: section for section in portrait.sections}


def _superscript(number: int) -> str:
    table = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
    return str(number).translate(table)


def _source_registry(
    portrait: BiologicalPortrait,
    extra_items: list[EvidenceItem] | None = None,
) -> list[SourceReference]:
    registry = list(portrait.sources)
    known = {source.evidence_id for source in registry}
    for item in extra_items or []:
        if item.evidence_id in known:
            continue
        value = item.value if isinstance(item.value, dict) else {}
        title = value.get("title") if isinstance(value, dict) else None
        year = value.get("publication_year") if isinstance(value, dict) else None
        summary = title or str(item.provenance.source_record_id)
        if year:
            summary = f"{summary} ({year})"
        registry.append(SourceReference(
            evidence_id=item.evidence_id,
            label=item.provenance.source_name or item.source,
            result_summary=summary,
            method_note="Résumé documentaire chargé à la demande" if item.type == "literature_abstract" else None,
            external_url=(
                item.provenance.source_locator
                if item.provenance.source_locator and item.provenance.source_locator.startswith("http")
                else None
            ),
        ))
        known.add(item.evidence_id)
    return registry


def _citation_map_from_registry(registry: list[SourceReference]) -> dict[str, int]:
    return {source.evidence_id: idx + 1 for idx, source in enumerate(registry)}


def _humanize_citations(text: str, registry: list[SourceReference]) -> str:
    mapping = _citation_map_from_registry(registry)

    def repl(match: re.Match[str]) -> str:
        evidence_id = match.group(1)
        number = mapping.get(evidence_id)
        return _superscript(number) if number is not None else ""

    return re.sub(r"\[([^\]]+)\]", repl, text)


def _render_source_list(
    portrait: BiologicalPortrait,
    indices: list[int],
    label: str = "Sources",
    key_prefix: str = "source",
) -> None:
    if not indices:
        return
    unique = list(dict.fromkeys(i for i in indices if 0 <= i < len(portrait.sources)))
    if not unique:
        return
    with st.popover(label):
        for idx in unique:
            source = portrait.sources[idx]
            st.markdown(f"**{source.label}**")
            if source.result_summary:
                st.write(source.result_summary)
            if source.method_note:
                st.caption(source.method_note)
            if source.external_url:
                st.link_button("Voir la source", source.external_url, key=f"{key_prefix}_{idx}")
            st.divider()


def _render_info_bundle(sections: list[PortraitSection], key_prefix: str) -> None:
    panels = []
    for section in sections:
        panels.extend(section.info_panels)
    if not panels:
        return
    with st.popover("ⓘ Comprendre"):
        for index, panel in enumerate(panels):
            st.markdown(f"**{panel.title}**")
            st.write(panel.body)
            if index < len(panels) - 1:
                st.divider()


def _render_citation_validation(validation) -> None:
    if validation.is_valid:
        st.caption("Traçabilité vérifiée")
    else:
        message = _INVALID_REASON_MESSAGES.get(validation.invalid_reason, validation.invalid_reason)
        st.warning(message)


def _render_source_registry(registry: list[SourceReference], cited_ids: list[str], key_prefix: str) -> None:
    mapping = _citation_map_from_registry(registry)
    used = sorted({mapping[eid] for eid in cited_ids if eid in mapping})
    if not used:
        return
    with st.popover("Sources"):
        for number in used:
            source = registry[number - 1]
            st.markdown(f"**{_superscript(number)} {source.label}**")
            if source.result_summary:
                st.write(source.result_summary)
            if source.method_note:
                st.caption(source.method_note)
            if source.external_url:
                st.link_button("Voir la source", source.external_url, key=f"{key_prefix}_{number}")
            st.divider()


def _stream_humanized(stream, registry: list[SourceReference], placeholder) -> str:
    raw = ""
    for chunk in stream:
        raw += chunk
        placeholder.markdown(_humanize_citations(raw, registry))
    return raw


def _format_number(value, decimals: int = 1, sign: bool = False) -> str:
    if value is None:
        return "—"
    try:
        number = float(value)
    except (TypeError, ValueError):
        return str(value)
    fmt = f"{{:{'+' if sign else ''}.{decimals}f}}"
    return fmt.format(number).replace(".", ",")


def _trend(a, b) -> str:
    if a is None or b is None:
        return ""
    if b > a:
        return "↑"
    if b < a:
        return "↓"
    return "="


def _human_value(value) -> str:
    if value is None:
        return "—"
    if isinstance(value, bool):
        return "oui" if value else "non"
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value)


def _compact_property(label: str, before, after, unit: str = "") -> None:
    arrow = _trend(before, after)
    unit_suffix = f" {unit}" if unit else ""
    before_text = _human_value(before)
    after_text = _human_value(after)
    st.markdown(
        f"<div class='property-box'><div class='property-label'>{label}</div>"
        f"<div class='property-value'>{before_text} → {after_text}{unit_suffix} <b>{arrow}</b></div></div>",
        unsafe_allow_html=True,
    )


def _all_source_indices(sections: list[PortraitSection]) -> list[int]:
    indices: list[int] = []
    for section in sections:
        indices.extend(section.source_indices)
    return list(dict.fromkeys(indices))
