"""
src/wilson_llm/orchestration/synthesis.py

SEUL fichier de ce paquet qui appelle le LLM ou effectue une récupération
réseau à la demande (littérature, domaines UniProt). Prend un résultat
DÉJÀ RÉSOLU (cf. variant_resolution.resolve_variant()) -- ne résout jamais
un variant lui-même, ne reconstruit jamais l'état du pipeline.

RÉSOLUTION / GÉNÉRATION SÉPARÉES (cf. session -- correction d'un problème
de performance réel) : une fonction couplait auparavant la résolution
déterministe ET l'appel LLM, empêchant le dashboard d'afficher quoi que ce
soit avant la fin de la génération Qwen (45-110s mesurés en session).
Désormais la résolution (variant_resolution.py) est TOUJOURS séparée, et
la génération (ce fichier) est appelée explicitement, à la demande (ex.
clic sur un bouton), jamais automatiquement.
"""

from __future__ import annotations

from wilson_llm.domain import EvidenceItem
from wilson_llm.evidence.item_builder import build_literature_evidence_items
from wilson_llm.generation.synthesizer import SynthesisResult, build_question_prompt, build_user_prompt, synthesize
from wilson_llm.orchestration.pipeline_state import VariantAnalysisResult, WilsonPipelineState
from wilson_llm.orchestration.variant_resolution import _display_label, resolve_variant


def _synthesis_label(result: VariantAnalysisResult) -> str:
    """Label lisible pour le prompt -- factorisé, réutilisé par generate_synthesis() et sa variante streaming."""
    return _display_label(
        result.identity,
        fallback=(
            result.identity.external_ids.clinvar_variation_id
            if result.identity and result.identity.external_ids.clinvar_variation_id
            else result.query
        ),
    )


def generate_synthesis(state: WilsonPipelineState, result: VariantAnalysisResult) -> SynthesisResult:
    """
    SEULE fonction BLOQUANTE de ce module qui appelle le LLM (via
    synthesize()) -- lente (45-110s mesurés en session selon le modèle
    local). À appeler explicitement, jamais automatiquement pendant la
    résolution. `result` doit déjà être résolu sans erreur (cf.
    variant_resolution.resolve_variant()).

    Pour un affichage progressif (streaming), utiliser
    generate_synthesis_stream() à la place -- cf. docstring dédiée.
    """
    return synthesize(
        _synthesis_label(result),
        result.evidence_items,
        state.provider,
        state.system_prompt,
        portrait=result.portrait,
    )


def generate_synthesis_stream(state: WilsonPipelineState, result: VariantAnalysisResult):
    """
    Version STREAMING de generate_synthesis() -- yield des fragments de
    texte au fur et à mesure de la génération (cf. session : corrige la
    lenteur PERÇUE, pas le temps réel de génération, qui reste identique).
    Destinée à st.write_stream() côté dashboard.

    IMPORTANT : ce générateur NE VALIDE AUCUNE CITATION. La validation
    (cf. generation/citations.py, validate_citations()) doit être faite par
    l'appelant sur le texte COMPLET une fois le flux épuisé -- st.write_stream
    retourne justement le texte accumulé complet à la fin du flux, exploitable
    directement pour cette validation a posteriori.
    """
    user_prompt = build_user_prompt(
        _synthesis_label(result),
        result.evidence_items,
        portrait=result.portrait,
    )
    yield from state.provider.generate_stream(system_prompt=state.system_prompt, user_prompt=user_prompt)


def generate_answer_stream(
    state: WilsonPipelineState,
    result: VariantAnalysisResult,
    question: str,
    extra_evidence_items: list[EvidenceItem] | None = None,
):
    """
    Réponse conversationnelle grounded sur le portrait du variant. Aucun
    retrieval implicite n'est déclenché ici : les preuves documentaires
    additionnelles doivent avoir été chargées explicitement par l'appelant.

    La validation des citations est effectuée côté interface sur le texte
    complet, exactement comme pour generate_synthesis_stream().
    """
    if result.portrait is None:
        raise ValueError("BiologicalPortrait absent : impossible d'interroger ce variant.")
    user_prompt = build_question_prompt(
        question=question,
        evidence_items=result.evidence_items,
        portrait=result.portrait,
        extra_evidence_items=extra_evidence_items,
    )
    yield from state.provider.generate_stream(
        system_prompt=state.system_prompt,
        user_prompt=user_prompt,
    )


_LITERATURE_ABSTRACT_LIMIT = 15  # cf. ingestion/literature.py -- limite explicite, jamais tous les PMID d'un coup


def fetch_literature_for_variant(result: VariantAnalysisResult) -> list[EvidenceItem]:
    """
    Récupère RÉELLEMENT jusqu'à _LITERATURE_ABSTRACT_LIMIT abstracts PubMed
    pour ce variant -- À LA DEMANDE (bouton dashboard), JAMAIS pendant
    build_pipeline_state() (volume/limite de taux NCBI, cf.
    ingestion/literature.py). Limite explicite documentée, pas un plafond
    caché : un variant comme p.Gly711Trp peut porter jusqu'à 88 PMID
    réels -- on n'en récupère qu'un sous-ensemble par appel.

    Retourne une liste vide si le variant n'a pas de PMID connus (aucune
    exception) -- appelant responsable d'afficher un message adapté.
    """
    from wilson_llm.ingestion.literature import fetch_pubmed_abstracts

    uc = result.evidence.uniprot_curated if result.evidence else None
    if uc is None or not uc.pubmed_refs:
        return []

    pmids_to_fetch = uc.pubmed_refs[:_LITERATURE_ABSTRACT_LIMIT]
    variation_id = result.identity.external_ids.clinvar_variation_id if result.identity else result.query
    abstracts = fetch_pubmed_abstracts(pmids_to_fetch)
    return build_literature_evidence_items(variation_id, abstracts)


def fetch_functional_domains(uniprot_accession: str = "P35670") -> dict[int, list]:
    """
    Récupère RÉELLEMENT les annotations de domaines/régions fonctionnelles
    depuis l'EBI Proteins API (source DIFFÉRENTE du JSON "Variation" déjà
    utilisé, cf. ingestion/uniprot.py) -- À LA DEMANDE, une fois par
    session (résultat réutilisable pour tous les variants, ces annotations
    ne dépendent pas d'un variant précis). Schéma confirmé sur une vraie
    réponse réelle pour P35670 cette session (6 domaines HMA, topologie
    complète, site actif, sites de liaison Cu(+)/Mg(2+) -- cf.
    ingestion/uniprot.py pour le détail).

    Retourne {position: [UniprotFeatureAnnotation, ...]} -- une position
    peut être couverte par plusieurs features qui se chevauchent.
    """
    from wilson_llm.ingestion.uniprot_domains import build_feature_annotations, fetch_uniprot_domains

    raw_features = fetch_uniprot_domains(uniprot_accession)
    annotations = build_feature_annotations(raw_features)

    by_position: dict[int, list] = {}
    for ann in annotations:
        for pos in range(ann.begin, ann.end + 1):
            by_position.setdefault(pos, []).append(ann)
    return by_position


def analyze_variant(state: WilsonPipelineState, query: str) -> VariantAnalysisResult:
    """
    Wrapper de compatibilité : resolve_variant() puis generate_synthesis()
    en un seul appel. serving/dashboard.py N'UTILISE PLUS cette fonction
    directement (il appelle resolve_variant()/generate_synthesis()
    séparément pour sortir le LLM du chemin critique de l'affichage) --
    conservée pour un usage hors interface qui voudrait tout en une fois.
    """
    result = resolve_variant(state, query)
    if result.error:
        return result
    result.synthesis = generate_synthesis(state, result)
    return result
