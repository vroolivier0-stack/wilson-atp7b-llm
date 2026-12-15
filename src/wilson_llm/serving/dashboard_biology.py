"""Sections biologiques 1 à 3 du portrait ATP7B.

Identité du variant, transformation biochimique, contexte protéique et
conséquences fonctionnelles prédites.
"""
from __future__ import annotations

import altair as alt
import pandas as pd
import streamlit as st

from wilson_llm.domain import BiologicalPortrait, PortraitSection
from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult
from wilson_llm.serving.dashboard_common import (
    _AA_FR,
    _PROTEIN_LENGTH,
    _all_source_indices,
    _compact_property,
    _render_info_bundle,
    _render_source_list,
)

def _identity_parts(result: VariantAnalysisResult) -> tuple[str, str, int | None]:
    if result.identity is None:
        return "", "", None
    annotation = next(
        (a for a in result.identity.protein_consequence_annotations if a.hgvs_p),
        None,
    )
    if annotation is None:
        return "", "", None
    wt = _AA_FR.get(annotation.ref_aa or "", annotation.ref_aa or "")
    mutant = _AA_FR.get(annotation.alt_aa or "", annotation.alt_aa or "")
    return wt, mutant, annotation.position


def _render_identity(result: VariantAnalysisResult) -> None:
    portrait = result.portrait
    if portrait is None:
        return
    wt, mutant, position = _identity_parts(result)
    st.markdown(f"<div class='eyebrow'>PORTRAIT DU MUTANT</div>", unsafe_allow_html=True)
    st.title(f"ATP7B — {portrait.identity_label}")
    if wt and mutant:
        pos = f" · position {position}" if position else ""
        st.markdown(f"### {wt} → {mutant}{pos}")
    elif wt and position and portrait.identity_label.endswith("*"):
        st.markdown(f"### {wt} → STOP · position {position}")
    if result.identity:
        ids = result.identity.external_ids
        details = []
        if ids.clinvar_variation_id:
            details.append(f"VariationID {ids.clinvar_variation_id}")
        if ids.rsid:
            details.append(ids.rsid)
        if details:
            st.caption(" · ".join(details))


# ---------------------------------------------------------------------------
# 1 — Transformation biochimique : toutes les propriétés au même endroit
# ---------------------------------------------------------------------------

def _render_biochemical_portrait(section: PortraitSection | None, portrait: BiologicalPortrait) -> None:
    st.markdown("## 1 · Transformation biochimique")
    if section is None:
        st.caption("Données moléculaires non disponibles pour ce variant.")
        return

    st.markdown(f"**{section.biological_statement}**")
    if section.visual_data.get("variant_effect") == "stop_gained":
        st.caption("Stop-gain : les propriétés d'un acide aminé mutant ne sont pas calculées, car aucun résidu standard ne remplace le résidu de référence.")
        actions = st.columns([1, 1, 6])
        with actions[0]:
            _render_info_bundle([section], "biochem")
        with actions[1]:
            _render_source_list(portrait, section.source_indices, key_prefix="biochem")
        return
    wt = section.visual_data.get("wild_type")
    mut = section.visual_data.get("mutant")

    if isinstance(wt, dict) and isinstance(mut, dict):
        c1, c2, c3 = st.columns(3)
        with c1:
            _compact_property("Masse", wt.get("mass_da"), mut.get("mass_da"), "Da")
            _compact_property("Charge", wt.get("charge"), mut.get("charge"))
        with c2:
            _compact_property("Volume", wt.get("volume_a3"), mut.get("volume_a3"), "Å³")
            _compact_property("Polarité", wt.get("polarity"), mut.get("polarity"))
        with c3:
            _compact_property("Hydrophobicité", wt.get("hydrophobicity_kd"), mut.get("hydrophobicity_kd"))
            _compact_property(
                "Aromaticité",
                "oui" if wt.get("is_aromatic") else "non",
                "oui" if mut.get("is_aromatic") else "non",
            )

        grantham = section.visual_data.get("grantham_distance")
        blosum = section.visual_data.get("blosum62_score")
        if grantham is not None or blosum is not None:
            details = []
            if grantham is not None:
                details.append(f"Grantham {float(grantham):.0f}")
            if blosum is not None:
                details.append(f"BLOSUM62 {float(blosum):+g}")
            st.caption("Mesures de dissemblance · " + " · ".join(details))

    actions = st.columns([1, 1, 6])
    with actions[0]:
        _render_info_bundle([section], "biochem")
    with actions[1]:
        _render_source_list(portrait, section.source_indices, key_prefix="biochem")


# ---------------------------------------------------------------------------
# 2 — ATP7B : localisation + conservation + structure en UNE vue intégrée
# ---------------------------------------------------------------------------

def _render_protein_map(localization: PortraitSection | None, position: int | None) -> None:
    if position is None:
        return
    base = pd.DataFrame([{"start": 1, "end": _PROTEIN_LENGTH, "track": "ATP7B"}])
    base_chart = alt.Chart(base).mark_bar(size=12).encode(
        x=alt.X("start:Q", scale=alt.Scale(domain=[1, _PROTEIN_LENGTH]), title="Position dans ATP7B (acides aminés)"),
        x2="end:Q",
        y=alt.Y("track:N", title=None),
    )

    chart = base_chart
    if localization is not None and localization.functional_annotations:
        features = pd.DataFrame([
            {"start": a.begin, "end": a.end, "track": a.name, "type": a.feature_type}
            for a in localization.functional_annotations
        ])
        feature_chart = alt.Chart(features).mark_bar(size=12).encode(
            x=alt.X("start:Q", scale=alt.Scale(domain=[1, _PROTEIN_LENGTH])),
            x2="end:Q",
            y=alt.Y("track:N", title=None),
            tooltip=["type:N", "track:N", "start:Q", "end:Q"],
        )
        chart = chart + feature_chart

    marker = alt.Chart(pd.DataFrame([{"position": position}])).mark_rule(strokeWidth=3).encode(
        x=alt.X("position:Q", scale=alt.Scale(domain=[1, _PROTEIN_LENGTH])),
        tooltip=[alt.Tooltip("position:Q", title="Résidu muté")],
    )
    st.altair_chart((chart + marker).properties(height=145), use_container_width=True)


def _render_protein_context(
    localization: PortraitSection | None,
    conservation: PortraitSection | None,
    structure: PortraitSection | None,
    portrait: BiologicalPortrait,
    position: int | None,
) -> None:
    st.markdown("## 2 · Position et contexte dans ATP7B")
    _render_protein_map(localization, position)

    c1, c2, c3 = st.columns(3)
    with c1:
        st.markdown("**Localisation**")
        if localization:
            st.write(localization.biological_statement)
        else:
            st.caption("Annotation fonctionnelle non disponible.")
    with c2:
        st.markdown("**Contrainte évolutive**")
        if conservation:
            st.write(conservation.biological_statement)
        else:
            st.caption("Données de conservation non disponibles.")
    with c3:
        st.markdown("**Contexte structural**")
        if structure:
            # Le statement structurel peut être long : on expose uniquement la première
            # conclusion et réserve les mesures APBS/voisinage au niveau Comprendre.
            first_sentence = structure.biological_statement.split(". ", 1)[0].strip()
            if first_sentence and not first_sentence.endswith("."):
                first_sentence += "."
            st.write(first_sentence or "Contexte structural disponible.")
            if "electrostatic_potential_kt_e" in structure.visual_data:
                st.caption("Environnement électrique caractérisé sur la protéine de référence ; effet mutant non calculé.")
        else:
            st.caption("Contexte structural non disponible.")

    sections = [s for s in [localization, conservation, structure] if s is not None]
    actions = st.columns([1, 1, 6])
    with actions[0]:
        _render_info_bundle(sections, "protein_context")
    with actions[1]:
        _render_source_list(
            portrait,
            _all_source_indices(sections),
            key_prefix="protein_context",
        )


# ---------------------------------------------------------------------------
# 3 — Conséquences : protéines et ARN, sans tableau de méthodes
# ---------------------------------------------------------------------------

def _prediction_counts(section: PortraitSection | None) -> tuple[int, int, int, int]:
    if section is None or not section.predictors:
        return 0, 0, 0, 0
    favors = sum(1 for p in section.predictors if p.direction == "favors_effect")
    not_favor = sum(1 for p in section.predictors if p.direction == "does_not_favor_effect")
    inconclusive = sum(1 for p in section.predictors if p.direction == "inconclusive")
    return favors, not_favor, inconclusive, len(section.predictors)


def _render_functional_consequences(
    predictions: PortraitSection | None,
    splicing: PortraitSection | None,
    portrait: BiologicalPortrait,
) -> None:
    st.markdown("## 3 · Conséquences soutenues ou prédites")
    c1, c2 = st.columns(2)

    with c1:
        with st.container(border=True):
            st.markdown("### Protéine")
            if predictions:
                st.write(predictions.biological_statement)
                favors, not_favor, inconclusive, total = _prediction_counts(predictions)
                if total:
                    bits = [f"{favors}/{total} en faveur d'un effet défavorable"]
                    if not_favor:
                        bits.append(f"{not_favor} ne va pas dans ce sens")
                    if inconclusive:
                        bits.append(f"{inconclusive} intermédiaire")
                    st.caption(" · ".join(bits))
            else:
                st.caption("Prédictions protéiques non disponibles.")

    with c2:
        with st.container(border=True):
            st.markdown("### ARN / épissage")
            if splicing:
                st.write(splicing.biological_statement)
                available = []
                if "spliceai" in splicing.visual_data:
                    available.append("méthode interprétable")
                if "pangolin" in splicing.visual_data:
                    available.append("méthode complémentaire")
                if available:
                    st.caption(" + ".join(available))
            else:
                st.caption("Prédictions d'épissage non disponibles.")

    sections = [s for s in [predictions, splicing] if s is not None]
    actions = st.columns([1, 1, 6])
    with actions[0]:
        _render_info_bundle(sections, "effects")
    with actions[1]:
        _render_source_list(portrait, _all_source_indices(sections), key_prefix="effects")
