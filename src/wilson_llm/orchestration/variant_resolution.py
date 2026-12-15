"""
src/wilson_llm/orchestration/variant_resolution.py

Résolution DÉTERMINISTE d'une requête (VariationID, rsID ou HGVSp) --
AUCUN appel LLM dans ce fichier. Travaille EXCLUSIVEMENT sur un
WilsonPipelineState déjà construit (cf. pipeline_state.py) : ne relit
jamais ClinVar/gnomAD, ne reconstruit jamais l'état. Rapide par
construction -- quelques recherches en mémoire, rien de plus.

Recherche par VariationID/rsID/HGVSp : correspondance EXACTE simple, pas de
fuzzy matching. Un variant absent du corpus curé retourne un résultat avec
`error` renseigné, jamais une exception qui casserait l'affichage Streamlit.

INTERPRÉTATION DES SCORES : ce module ne recalcule JAMAIS un seuil. Il
appelle exclusivement evidence/score_interpretation.py, seule source de
vérité sur les seuils.

FORMATAGE DE LA FRÉQUENCE : _format_allele_frequency() effectue UNIQUEMENT
une conversion déterministe d'unité, JAMAIS un qualificatif ("rare", "très
rare") -- un tel qualificatif nécessiterait un seuil scientifique documenté
qui n'existe pas encore dans ce projet.
"""

from __future__ import annotations

from dataclasses import dataclass

from wilson_llm.domain import GnomadMatchStatus, UniprotFeatureAnnotation, VariantIdentity
from wilson_llm.evidence.item_builder import (
    build_domain_evidence_items,
    build_evidence_items,
    build_residue_evidence_items,
)
from wilson_llm.evidence.portrait_builder import build_biological_portrait
from wilson_llm.evidence.score_interpretation import interpret_conservation, interpret_insilico_scores, interpret_structure
from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult, WilsonPipelineState


@dataclass
class VariantSummaryRow:
    """Une ligne du listing des variants ATP7B curés -- déterministe, aucun appel LLM."""
    variation_id: str | None
    hgvs_p: str | None
    classification: str | None
    molecular_consequence: str
    protein_position: int | None
    gnomad_status: str  # valeur brute de GnomadMatchStatus (ex. "matched") -- le dashboard traduit l'affichage
    allele_frequency: float | None


def _format_allele_frequency(af: float | None) -> str | None:
    """
    Conversion DÉTERMINISTE pour lecture humaine -- UNIQUEMENT un changement
    d'unité, JAMAIS un qualificatif ("rare", "très rare"). Un tel
    qualificatif nécessiterait un seuil scientifique documenté qui n'existe
    pas encore dans ce projet -- contrainte explicite, pas un oubli.
    """
    if af is None:
        return None
    per_million = af * 1_000_000
    if per_million < 0.1:
        return f"< 0,1 allèle par million (valeur exacte : {af:.3e})"
    formatted = f"{per_million:.1f}".replace(".", ",")
    plural = "s" if per_million >= 2 else ""
    return f"≈ {formatted} allèle{plural} par million"


def list_variant_summaries(state: WilsonPipelineState) -> list[VariantSummaryRow]:
    """
    Listing DÉTERMINISTE des identités du corpus curé -- AUCUN appel LLM.
    Une ligne par VariantIdentity porteuse d'un clinvar_variation_id (les
    autres seraient hors périmètre evidence actuel).
    """
    rows: list[VariantSummaryRow] = []
    for identity in state.identities:
        vid = identity.external_ids.clinvar_variation_id
        evidence = state.evidence_by_vid.get(vid) if vid else None

        hgvs_p = next(
            (a.hgvs_p for a in identity.protein_consequence_annotations if a.hgvs_p),
            None,
        )
        position = next(
            (a.position for a in identity.protein_consequence_annotations if a.position),
            None,
        )

        classification = None
        consequence = ""
        gnomad_status = "inconnu"
        af = None
        if evidence:
            if evidence.clinvar:
                classification = evidence.clinvar.germline_classification
                consequence = ", ".join(evidence.clinvar.molecular_consequence_raw)
            if evidence.gnomad:
                gnomad_status = evidence.gnomad.status.value
                af = evidence.gnomad.af

        rows.append(VariantSummaryRow(
            variation_id=vid,
            hgvs_p=hgvs_p,
            classification=classification,
            molecular_consequence=consequence,
            protein_position=position,
            gnomad_status=gnomad_status,
            allele_frequency=af,
        ))
    return rows


def _find_identity(state: WilsonPipelineState, query: str) -> VariantIdentity | None:
    """Correspondance EXACTE par VariationID, rsID, ou HGVSp -- pas de fuzzy matching."""
    query = query.strip()
    for identity in state.identities:
        if identity.external_ids.clinvar_variation_id == query:
            return identity
        if identity.external_ids.rsid == query:
            return identity
        for annotation in identity.protein_consequence_annotations:
            if annotation.hgvs_p == query:
                return identity
    return None


def _display_label(identity: VariantIdentity, fallback: str) -> str:
    """HGVSp si disponible (le plus lisible), sinon le fallback fourni (ex. la requête d'origine)."""
    for annotation in identity.protein_consequence_annotations:
        if annotation.hgvs_p:
            return annotation.hgvs_p
    return fallback


def resolve_variant(
    state: WilsonPipelineState,
    query: str,
    functional_annotations: list[UniprotFeatureAnnotation] | None = None,
) -> VariantAnalysisResult:
    """
    Résolution DÉTERMINISTE SEULE -- AUCUN appel LLM ici. Rapide : quelques
    recherches dans les identités déjà en mémoire (state.identities,
    state.evidence_by_vid), rien de plus. Ne relit JAMAIS ClinVar/gnomAD,
    ne reconstruit JAMAIS build_pipeline_state() -- travaille exclusivement
    sur le WilsonPipelineState déjà construit/caché, passé en paramètre.

    `.synthesis` reste None sur le résultat retourné -- à générer séparément
    via synthesis.generate_synthesis(), à la demande.
    """
    identity = _find_identity(state, query)
    if identity is None:
        return VariantAnalysisResult(
            query=query,
            error=f"Aucun variant trouvé pour {query!r} dans le corpus curé actuel.",
        )

    variation_id = identity.external_ids.clinvar_variation_id
    evidence = state.evidence_by_vid.get(variation_id) if variation_id else None
    if evidence is None:
        return VariantAnalysisResult(
            query=query,
            identity=identity,
            error=(
                f"Identité résolue (VariationID={variation_id}), mais aucune VariantEvidence "
                "construite pour ce variant -- hors périmètre MVP (cf. evidence/source_builder.py) "
                "si ce variant n'a pas d'ancrage ClinVar exploitable."
            ),
        )

    evidence_items = build_evidence_items(variation_id, evidence)
    insilico_scores = interpret_insilico_scores(evidence.gnomad) if evidence.gnomad else {}

    residue_context = state.residue_context_by_vid.get(variation_id)
    consurf = residue_context.consurf if residue_context else None
    alphafold = residue_context.alphafold if residue_context else None
    electrostatic = residue_context.electrostatic_potential_kt_e if residue_context else None

    conservation_scores = (
        interpret_conservation(evidence.gnomad, consurf) if (evidence.gnomad or consurf) else {}
    )
    structure_scores = interpret_structure(alphafold, electrostatic)

    if residue_context is not None:
        evidence_items = evidence_items + build_residue_evidence_items(variation_id, residue_context)

    position = next(
        (a.position for a in identity.protein_consequence_annotations if a.position is not None),
        None,
    )
    if position is not None and functional_annotations:
        evidence_items = evidence_items + build_domain_evidence_items(
            variation_id, position, functional_annotations
        )

    rarity_display = (
        _format_allele_frequency(evidence.gnomad.af)
        if evidence.gnomad and evidence.gnomad.status == GnomadMatchStatus.MATCHED
        else None
    )

    portrait = build_biological_portrait(
        query=query,
        identity_label=_display_label(identity, query),
        evidence=evidence,
        residue_context=residue_context,
        position=position,
        insilico_scores=insilico_scores,
        evidence_items=evidence_items,
        functional_annotations=functional_annotations or [],
    )

    return VariantAnalysisResult(
        query=query,
        identity=identity,
        evidence=evidence,
        evidence_items=evidence_items,
        insilico_scores=insilico_scores,
        conservation_scores=conservation_scores,
        structure_scores=structure_scores,
        residue_context=residue_context,
        rarity_display=rarity_display,
        portrait=portrait,
        synthesis=None,
        error=None,
    )
