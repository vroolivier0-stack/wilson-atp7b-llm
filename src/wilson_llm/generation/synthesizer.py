"""
src/wilson_llm/generation/synthesizer.py

Construit le prompt utilisateur à partir des EvidenceItem, appelle le
LLMProvider, puis valide les citations produites. C'est le point de
jonction entre la branche structurée (evidence/) et la génération.

SynthesisResult est un type LOCAL à ce module (même principe que
RawVariantCandidate dans normalization/variants.py) : domain/models.py est
figé et ne définit pas encore GroundedAnswer (contrat documentaire différé,
cf. docstring de domain/models.py). SynthesisResult n'anticipe pas ce futur
contrat -- c'est un type de travail propre à la branche structurée
uniquement.

Format des blocs de preuve dans le prompt : "[evidence_id] (type,
source=...) = valeur", un par ligne -- volontairement simple et lisible,
pas un format structuré (JSON) qui ajouterait de la complexité sans
bénéfice clair pour un LLM de génération de texte.
"""

from __future__ import annotations

from dataclasses import dataclass

from wilson_llm.domain import BiologicalPortrait, EvidenceItem
from wilson_llm.generation.citations import CitationValidationResult, validate_citations
from wilson_llm.generation.provider import LLMProvider


@dataclass
class SynthesisResult:
    text: str
    evidence_items: list[EvidenceItem]
    citation_validation: CitationValidationResult


def _format_scalar(value: object) -> str:
    """Formate un scalaire pour le prompt -- floats à 4 chiffres significatifs, reste inchangé."""
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def _format_value(value: object) -> str:
    """
    Formatage COMPACT pour réduire la taille du prompt envoyé au LLM (donc
    le temps de préfill, cf. session -- latence réelle mesurée à ~110s pour
    une synthèse complète). Remplace le repr Python par défaut (accolades,
    guillemets systématiques, floats à pleine précision) par une notation
    clé=valeur dense, sans perte d'information significative pour la
    synthèse : on ne réduit ici que le bruit syntaxique, jamais le contenu.
    """
    if isinstance(value, dict):
        return "; ".join(f"{k}={_format_scalar(v)}" for k, v in value.items())
    if isinstance(value, list):
        return ", ".join(str(v) for v in value)
    return _format_scalar(value)


def _format_evidence_block(item: EvidenceItem) -> str:
    caveat_suffix = f" [CAVEATS: {'; '.join(item.caveats)}]" if item.caveats else ""
    # source omis : déjà présent en préfixe de evidence_id (ex. "gnomad:...").
    return f"[{item.evidence_id}] ({item.type}) {_format_value(item.value)}{caveat_suffix}"


def _portrait_source_ids(portrait: BiologicalPortrait, indices: list[int]) -> list[str]:
    ids: list[str] = []
    for idx in indices:
        if 0 <= idx < len(portrait.sources):
            ids.append(portrait.sources[idx].evidence_id)
    return ids


def _format_portrait_for_prompt(portrait: BiologicalPortrait) -> str:
    """
    Transforme le portrait déterministe en texte compact pour le LLM.

    Les phrases biologiques sont déjà produites par evidence/translation.py :
    le LLM ne doit donc PAS réinterpréter les scores bruts. Les evidence_id
    restent présents uniquement comme ancres internes de citation.
    """
    lines: list[str] = [
        f"PORTRAIT BIOLOGIQUE DÉTERMINISTE — {portrait.identity_label}",
        "",
        "L'ESSENTIEL :",
    ]
    for row in portrait.essentials:
        ids = _portrait_source_ids(portrait, row.source_indices)
        suffix = " " + " ".join(f"[{eid}]" for eid in ids) if ids else ""
        lines.append(f"- {row.label} : {row.statement}{suffix}")

    lines.append("")
    lines.append("AXES BIOLOGIQUES :")
    for section in portrait.sections:
        ids = _portrait_source_ids(portrait, section.source_indices)
        suffix = " " + " ".join(f"[{eid}]" for eid in ids) if ids else ""
        lines.append(f"- {section.title} : {section.biological_statement}{suffix}")

    if portrait.missing_dimensions:
        lines.append("")
        lines.append("LIMITES / DIMENSIONS NON COUVERTES :")
        for item in portrait.missing_dimensions:
            lines.append(f"- {item}")

    return "\n".join(lines)


def build_user_prompt(
    variant_label: str,
    evidence_items: list[EvidenceItem],
    portrait: BiologicalPortrait | None = None,
) -> str:
    """
    Prompt utilisateur principal.

    V2 : quand BiologicalPortrait est disponible, le LLM reçoit la même
    traduction biologique déterministe que le dashboard. Les EvidenceItem
    restent la liste d'autorité pour les citations et la validation anti-
    fabrication, mais ne servent plus de matériau brut principal à raisonner.

    Le chemin historique (EvidenceItem bruts) reste disponible en fallback
    pour compatibilité hors dashboard.
    """
    if portrait is not None:
        portrait_text = _format_portrait_for_prompt(portrait)
        allowed = ", ".join(source.evidence_id for source in portrait.sources)
        return (
            f"Variant : {variant_label}\n\n"
            f"{portrait_text}\n\n"
            "RÈGLES DE SYNTHÈSE :\n"
            "- Synthétise les RELATIONS entre les axes ci-dessus ; ne récite pas les valeurs brutes.\n"
            "- N'invente aucun mécanisme causal qui n'est pas explicitement soutenu.\n"
            "- Distingue observation humaine, prédiction computationnelle, contexte structural et littérature.\n"
            "- Mentionne les limites réellement pertinentes.\n"
            "- Chaque affirmation factuelle doit porter au moins une citation interne [evidence_id].\n"
            "- Utilise uniquement les identifiants autorisés ci-dessous ; ils seront masqués dans l'interface après validation.\n"
            f"Identifiants de citation autorisés : {allowed}\n\n"
            "Produis 3 blocs courts maximum, en français, orientés portrait du mutant : transformation/contexte ; conséquences/observations ; humain/clinique/limites."
        )

    if not evidence_items:
        return (
            f"Variant : {variant_label}\n\n"
            "Aucune preuve structurée disponible pour ce variant dans le jeu de données actuel."
        )

    blocks = "\n".join(_format_evidence_block(item) for item in evidence_items)
    example_id = evidence_items[0].evidence_id
    return (
        f"Variant : {variant_label}\n\n"
        f"Preuves disponibles (cite-les par leur identifiant exact entre crochets, "
        f"ex. [{example_id}]) :\n"
        f"{blocks}\n\n"
        "Synthétise ce que ces preuves indiquent sur ce variant."
    )


def synthesize(
    variant_label: str,
    evidence_items: list[EvidenceItem],
    provider: LLMProvider,
    system_prompt: str,
    portrait: BiologicalPortrait | None = None,
) -> SynthesisResult:
    """
    Point d'entrée principal : construit le prompt, appelle le provider,
    valide les citations produites contre le bundle réellement transmis.
    """
    user_prompt = build_user_prompt(variant_label, evidence_items, portrait=portrait)
    raw_text = provider.generate(system_prompt=system_prompt, user_prompt=user_prompt)
    validation = validate_citations(raw_text, evidence_items)
    return SynthesisResult(
        text=raw_text,
        evidence_items=evidence_items,
        citation_validation=validation,
    )

def build_question_prompt(
    question: str,
    evidence_items: list[EvidenceItem],
    portrait: BiologicalPortrait,
    extra_evidence_items: list[EvidenceItem] | None = None,
) -> str:
    """
    Prompt de question/réponse grounded sur le même BiologicalPortrait que le
    dashboard. Les éventuelles preuves documentaires chargées à la demande
    (résumés PubMed) sont ajoutées comme contexte supplémentaire, sans
    modifier le portrait déterministe.
    """
    extras = extra_evidence_items or []
    all_items = evidence_items + extras
    allowed = ", ".join(item.evidence_id for item in all_items)

    extra_block = ""
    if extras:
        extra_block = (
            "\n\nPREUVES DOCUMENTAIRES CHARGÉES À LA DEMANDE :\n"
            + "\n".join(_format_evidence_block(item) for item in extras)
        )

    return (
        f"QUESTION : {question.strip()}\n\n"
        f"{_format_portrait_for_prompt(portrait)}"
        f"{extra_block}\n\n"
        "CONSIGNES POUR CETTE QUESTION :\n"
        "- Réponds directement à la question, en français clair.\n"
        "- Utilise uniquement le portrait et les preuves documentaires ci-dessus.\n"
        "- Ne récite pas toutes les dimensions si elles ne sont pas utiles à la réponse.\n"
        "- Si la question demande un mécanisme, distingue ce qui est soutenu, seulement suggéré, ou non disponible.\n"
        "- Si la littérature spécifique n'est pas chargée ou ne répond pas à la question, dis-le explicitement.\n"
        "- Chaque fait doit porter une citation interne [evidence_id].\n"
        f"Identifiants de citation autorisés : {allowed}\n"
    )
