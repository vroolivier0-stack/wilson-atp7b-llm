"""
src/wilson_llm/ingestion/consurf.py

Parse le fichier de grades ConSurf (conservation évolutive par position) en
ConsurfEvidence, keyed par position protéique. Format vérifié sur le vrai
fichier réel (ATP7B_Wilson_1_consurf_grades.txt, 1465 lignes -- couverture
complète et exacte de P35670, aucun trou, aucune erreur de parsing sur
l'intégralité du fichier).

Format réel (colonnes séparées par tabulations, en-tête explicatif fourni
par l'outil lui-même en tête de fichier) :
    POS  SEQ  ATOM  SCORE  COLOR  CONFIDENCE_INTERVAL  B/E  F/S  MSA_DATA  RESIDUE_VARIETY

- COLOR (grade 1-9, 9=le plus conservé) peut porter un suffixe '*' signalant
  une confiance réduite (documenté par l'outil : différence de couleur de
  l'intervalle de confiance > 3, ou MSA < 6 séquences). Affecte 13/1465
  positions (0.9%) sur notre fichier réel -- signal reconnu mais non capturé
  dans un champ dédié (ConsurfEvidence n'en prévoit pas) : gap mineur
  documenté, pas un contournement silencieux.
- CONFIDENCE INTERVAL : "borne_basse, borne_haute  grade_bas,grade_haut" --
  seules les deux bornes numériques sont extraites.
- MSA DATA : "aligné/total" (ex. "143/150") -- converti en ratio.
- B/E toujours renseigné sur notre fichier réel (jamais vide) ; F/S
  fréquemment vide (résidu ni particulièrement fonctionnel ni structural).

Jointure avec le reste du pipeline : par POSITION protéique (P35670), pas
par variant -- un même ConsurfEvidence s'applique à toute substitution à
cette position, indépendamment de l'acide aminé mutant. Cohérent avec
ResidueContext (domain/models.py), qui n'a jamais été peuplé jusqu'ici.
"""

from __future__ import annotations

import re
from pathlib import Path

from wilson_llm.domain import ConsurfEvidence

_CONFIDENCE_INTERVAL_PATTERN = re.compile(r"\s*(-?\d+\.\d+),\s*(-?\d+\.\d+)")


class ConsurfParsingError(RuntimeError):
    """Structure de fichier ConSurf inattendue -- jamais absorbée silencieusement."""


def _parse_confidence_interval(field: str) -> tuple[float | None, float | None]:
    match = _CONFIDENCE_INTERVAL_PATTERN.match(field)
    if not match:
        return None, None
    return float(match.group(1)), float(match.group(2))


def parse_consurf_grades(path: Path) -> dict[int, ConsurfEvidence]:
    """
    Retourne {position_protéique: ConsurfEvidence}. Fail-fast si la
    structure de l'en-tête n'est pas reconnue (colonnes manquantes) --
    jamais un dict vide silencieux en cas de format inattendu.
    """
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    result: dict[int, ConsurfEvidence] = {}
    started = False
    for line in lines:
        if line.strip().startswith("POS") and "SEQ" in line:
            started = True
            continue
        if not started:
            continue
        stripped = line.strip()
        if not stripped or not stripped[0].isdigit():
            continue

        parts = line.split("\t")
        if len(parts) < 10:
            raise ConsurfParsingError(
                f"{path} : ligne avec seulement {len(parts)} champs (10 attendus) -- "
                f"format inattendu : {line!r}"
            )

        pos = int(parts[0].strip())
        grade = int(parts[4].strip().rstrip("*"))
        confidence_low, confidence_high = _parse_confidence_interval(parts[5])
        buried_exposed = parts[6].strip() or None
        functional_structural = parts[7].strip() or None

        msa_field = parts[8].strip()
        msa_coverage = None
        if "/" in msa_field:
            aligned_str, total_str = msa_field.split("/")
            try:
                aligned, total = int(aligned_str), int(total_str)
                if total > 0:
                    msa_coverage = aligned / total
            except ValueError:
                pass

        residue_variety = parts[9].strip() or None

        result[pos] = ConsurfEvidence(
            score=float(parts[3].strip()),
            grade=grade,
            confidence_low=confidence_low,
            confidence_high=confidence_high,
            buried_exposed=buried_exposed,
            functional_structural=functional_structural,
            msa_coverage=msa_coverage,
            residue_variety=residue_variety,
        )

    if not result:
        raise ConsurfParsingError(f"{path} : aucune ligne de données trouvée après l'en-tête.")

    return result