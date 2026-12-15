"""
src/wilson_llm/generation/citations.py

Validation DÉTERMINISTE des citations produites par le LLM contre le bundle
d'EvidenceItem réellement fourni. C'est le garde-fou anti-hallucination
central du projet (cf. discussion d'architecture initiale) : le LLM cite un
evidence_id entre crochets, ce module vérifie que cet identifiant existe
réellement dans ce qui lui a été transmis -- rien de plus, rien de moins.

Format de citation attendu : "[evidence_id]" (ex.
"[clinvar:555609:classification]"), où evidence_id reprend EXACTEMENT
l'identifiant fourni dans le prompt (cf. generation/synthesizer.py). Pas de
numérotation indirecte type "[1]"/"[E1]" : citer directement l'identifiant
stable évite une étape de mapping supplémentaire qui pourrait elle-même
introduire une erreur.

Ce module ne juge PAS si le contenu de la phrase correspond réellement à la
valeur de la preuve citée (vérification sémantique, hors périmètre ici) --
seulement si l'identifiant cité existe dans le bundle. Une extension future
pourrait vérifier la correspondance sémantique, mais ce n'est pas fait ici.

CORRECTION (session, premier test réel) : une synthèse SANS AUCUNE citation
alors que des EvidenceItem étaient disponibles doit être considérée
INVALIDE -- constaté concrètement sur un premier essai réel (llama3.2 local,
4 preuves fournies, 0 citation produite). `has_fabricated_citations=False`
seul est trompeur dans ce cas : ça dit "rien d'inventé", pas "correctement
sourcé". Distinction conservée : si AUCUNE preuve n'était disponible
(evidence_items vide), l'absence de citation reste légitime (réponse
"preuves insuffisantes" sans rien à citer) -- ce n'est PAS le même cas que
des preuves fournies puis ignorées.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from wilson_llm.domain import EvidenceItem

# Un evidence_id est de la forme "source:variation_id:aspect" -- alphanumérique,
# ':', '.', '_', '-' uniquement (cf. convention établie dans evidence/builder.py).
_CITATION_PATTERN = re.compile(r"\[([A-Za-z0-9_.:\-]+)\]")


@dataclass
class CitationValidationResult:
    cited_ids: list[str] = field(default_factory=list)
    unknown_ids: list[str] = field(default_factory=list)
    # Y avait-il des EvidenceItem à citer ? Nécessaire pour distinguer
    # "preuves ignorées" (invalide) de "aucune preuve, rien à citer" (valide).
    evidence_was_available: bool = True

    @property
    def has_fabricated_citations(self) -> bool:
        """True si au moins une citation ne correspond à AUCUN evidence_id du bundle."""
        return len(self.unknown_ids) > 0

    @property
    def has_missing_citations(self) -> bool:
        """
        True si des preuves étaient disponibles mais qu'AUCUNE n'a été citée.
        Ne se déclenche PAS si evidence_items était vide (rien à citer est
        légitime dans ce cas -- ex. réponse "preuves insuffisantes").
        """
        return self.evidence_was_available and len(self.cited_ids) == 0

    @property
    def is_valid(self) -> bool:
        """Verdict global : ni citation fabriquée, ni citations manquantes alors que des preuves existaient."""
        return not self.has_fabricated_citations and not self.has_missing_citations

    @property
    def invalid_reason(self) -> str | None:
        """"fabricated_citations", "missing_citations", ou None si valide. Fabricated prime si les deux surviennent."""
        if self.has_fabricated_citations:
            return "fabricated_citations"
        if self.has_missing_citations:
            return "missing_citations"
        return None

    @property
    def cited_known_ids(self) -> list[str]:
        """Citations qui correspondent bien à une preuve réelle du bundle."""
        return [cid for cid in self.cited_ids if cid not in self.unknown_ids]


def extract_cited_evidence_ids(text: str) -> list[str]:
    """Extrait toutes les citations "[evidence_id]" présentes dans le texte, dans l'ordre d'apparition."""
    return _CITATION_PATTERN.findall(text)


def validate_citations(text: str, evidence_items: list[EvidenceItem]) -> CitationValidationResult:
    """
    Vérifie que chaque citation "[evidence_id]" du texte correspond à un
    EvidenceItem réellement présent dans evidence_items, ET que le texte
    cite au moins une preuve si des preuves étaient disponibles.
    Déterministe, aucun appel LLM ici.
    """
    valid_ids = {item.evidence_id for item in evidence_items}
    cited_ids = extract_cited_evidence_ids(text)
    unknown_ids = [cid for cid in cited_ids if cid not in valid_ids]
    return CitationValidationResult(
        cited_ids=cited_ids,
        unknown_ids=unknown_ids,
        evidence_was_available=bool(evidence_items),
    )