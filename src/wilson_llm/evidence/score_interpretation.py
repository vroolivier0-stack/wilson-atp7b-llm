"""Deterministic interpretation of prediction, conservation and structure scores."""

from __future__ import annotations

from enum import Enum
from wilson_llm.domain import AlphafoldStructural, ConsurfEvidence, GnomadEvidence, GnomadMatchStatus

PHYLOP_CONSERVED_THRESHOLD = 2.27

CONSURF_HIGH_GRADE_THRESHOLD = 8

PLDDT_HIGH_THRESHOLD = 90

PLDDT_MEDIUM_THRESHOLD = 70

PLDDT_LOW_THRESHOLD = 50

class ScoreDirection(str, Enum):
    """
    Direction structurée d'une interprétation -- calculée EN MÊME TEMPS que
    le texte, à partir du MÊME seuil, jamais redéduite en cherchant des
    mots-clés dans le texte produit (cf. bug de session : le mot "délétère"
    apparaît dans le texte SIFT/PolyPhen même pour un résultat toléré/bénin,
    car il y décrit l'ÉCHELLE, pas le résultat pour ce variant -- une
    recherche de mots-clés produisait donc de faux positifs ET de faux
    négatifs, vérifié concrètement sur p.Gly711Trp).

    Noms délibérément NEUTRES (pas CONCERNING/REASSURING, jugés trop
    connotés médicalement pour CADD/REVEL/SpliceAI, cf. correction de
    session) -- décrivent la direction statistique du résultat, pas un
    jugement clinique.
    """
    FAVORS_EFFECT = 'favors_effect'
    DOES_NOT_FAVOR_EFFECT = 'does_not_favor_effect'
    INCONCLUSIVE = 'inconclusive'

def _interpret_spliceai(score: float) -> tuple[str, ScoreDirection]:
    if score >= 0.8:
        return (f"{score} -- élevé (seuil usuel >=0.8) : signal d'épissage fort", ScoreDirection.FAVORS_EFFECT)
    if score >= 0.5:
        return (f"{score} -- modéré (seuil usuel >=0.5) : signal d'épissage possible", ScoreDirection.FAVORS_EFFECT)
    if score >= 0.2:
        return (f"{score} -- limite (seuil usuel >=0.2) : signal d'épissage à surveiller", ScoreDirection.INCONCLUSIVE)
    return (f"{score} -- faible (seuil usuel <0.2) : signal d'épissage peu probable", ScoreDirection.DOES_NOT_FAVOR_EFFECT)

def _interpret_sift(score_str: str | None) -> tuple[str | None, ScoreDirection | None]:
    try:
        score = float(score_str) if score_str not in (None, '') else None
    except ValueError:
        return (None, None)
    if score is None:
        return (None, None)
    if score < 0.05:
        return (f'{score_str} -- délétère prédit (seuil usuel <0.05 ; échelle SIFT inversée, proche de 0 = délétère)', ScoreDirection.FAVORS_EFFECT)
    return (f'{score_str} -- toléré prédit (>=0.05 ; échelle SIFT inversée, proche de 0 = délétère)', ScoreDirection.DOES_NOT_FAVOR_EFFECT)

def _interpret_polyphen(score_str: str | None) -> tuple[str | None, ScoreDirection | None]:
    try:
        score = float(score_str) if score_str not in (None, '') else None
    except ValueError:
        return (None, None)
    if score is None:
        return (None, None)
    if score >= 0.85:
        return (f'{score_str} -- probablement délétère prédit (échelle 0=bénin à 1=délétère)', ScoreDirection.FAVORS_EFFECT)
    if score >= 0.45:
        return (f'{score_str} -- possiblement délétère prédit (échelle 0=bénin à 1=délétère)', ScoreDirection.INCONCLUSIVE)
    return (f'{score_str} -- bénin prédit (échelle 0=bénin à 1=délétère)', ScoreDirection.DOES_NOT_FAVOR_EFFECT)

def _interpret_cadd(score: float) -> tuple[str, ScoreDirection]:
    if score >= 20:
        return (f'{score} -- au-dessus du seuil indicatif de 20 souvent cité ("top 1% délétère" du génome, pas un consensus clinique absolu)', ScoreDirection.FAVORS_EFFECT)
    return (f'{score} -- sous le seuil indicatif de 20 souvent cité (pas un consensus clinique absolu)', ScoreDirection.DOES_NOT_FAVOR_EFFECT)

def _interpret_revel(score: float) -> tuple[str, ScoreDirection]:
    if score >= 0.5:
        return (f'{score} -- au-dessus du seuil indicatif de 0.5 souvent cité (pas un consensus absolu)', ScoreDirection.FAVORS_EFFECT)
    return (f'{score} -- sous le seuil indicatif de 0.5 souvent cité (pas un consensus absolu)', ScoreDirection.DOES_NOT_FAVOR_EFFECT)

def _interpret_phylop(score: float) -> str:
    """
    Seuil documenté : phyloP >= PHYLOP_CONSERVED_THRESHOLD correspond à une
    conservation statistiquement significative à FDR 0.05, sur un alignement
    de 240 mammifères (projet Zoonomia) -- PMC11865589. Repère méthodologique
    CONTEXTUALISÉ à cet alignement précis, pas un seuil clinique universel :
    la direction (positif=conservé/évolution plus lente que neutre,
    négatif=accéléré/plus rapide que neutre) est établie largement dans la
    littérature ; la valeur exacte du seuil reste indicative. gnomAD
    confirme phyloP parmi ses annotations fonctionnelles (notes de version
    gnomAD v4.0) sans préciser l'alignement exact utilisé pour cette
    colonne -- non recoupé avec Zoonomia, même politique de réserve que
    pour CADD/REVEL.
    """
    if score >= PHYLOP_CONSERVED_THRESHOLD:
        return f'{score:.3g} -- position fortement conservée (seuil documenté >={PHYLOP_CONSERVED_THRESHOLD}, FDR 0.05, alignement mammifères/Zoonomia)'
    if score < 0:
        return f'{score:.3g} -- évolution accélérée à cette position (score négatif)'
    return f'{score:.3g} -- pas de conservation statistiquement significative selon ce seuil'

def _interpret_consurf_grade(grade: int) -> str:
    """
    Grade 1-9, où 9 = le plus conservé -- légende DOCUMENTÉE PAR L'OUTIL
    LUI-MÊME (en tête du fichier de grades ConSurf réel), pas un seuil
    externe inventé ici.
    """
    if grade >= CONSURF_HIGH_GRADE_THRESHOLD:
        return f'grade {grade}/9 -- extrêmement conservé'
    if grade >= 6:
        return f'grade {grade}/9 -- fortement conservé'
    if grade >= 4:
        return f'grade {grade}/9 -- conservation modérée'
    return f'grade {grade}/9 -- variable'

def interpret_conservation(gn: GnomadEvidence | None, consurf: ConsurfEvidence | None=None) -> dict[str, dict[str, float | str | None]]:
    """
    Axe "Conservation évolutive" -- DISTINCT de interpret_insilico_scores().
    phyloP et ConSurf mesurent tous deux l'importance évolutive d'une
    POSITION (indépendamment de la substitution précise qui s'y produit),
    pas l'effet prédit d'une substitution comme CADD/REVEL/SIFT/PolyPhen --
    ne jamais les mélanger dans une même famille (cf. session).

    ConSurf rejoint maintenant cette fonction, comme prévu dès l'intégration
    de phyloP -- même forme de retour ({métrique: {"raw":..., "interpretation":...}}),
    deux sources indépendantes contribuant au même axe biologique.
    """
    result: dict[str, dict[str, float | str | None]] = {}
    if gn is not None and gn.status == GnomadMatchStatus.MATCHED and (gn.phylop is not None):
        result['phylop'] = {'raw': gn.phylop, 'interpretation': _interpret_phylop(gn.phylop)}
    if consurf is not None:
        result['consurf_grade'] = {'raw': consurf.grade, 'interpretation': _interpret_consurf_grade(consurf.grade)}
    return result

def _interpret_plddt(plddt: float) -> str:
    """
    Ce sont des seuils de CONFIANCE DU MODÈLE, pas des seuils biologiques --
    une faible valeur signale une prédiction structurale incertaine, jamais
    un fait établi sur la protéine elle-même.
    """
    if plddt > PLDDT_HIGH_THRESHOLD:
        return f'{plddt:.1f} -- très haute confiance du modèle structural'
    if plddt > PLDDT_MEDIUM_THRESHOLD:
        return f'{plddt:.1f} -- confiance correcte du modèle structural'
    if plddt > PLDDT_LOW_THRESHOLD:
        return f'{plddt:.1f} -- faible confiance du modèle structural'
    return f'{plddt:.1f} -- très faible confiance (région potentiellement désordonnée)'

def interpret_structure(alphafold: AlphafoldStructural | None, electrostatic_potential_kt_e: float | None=None) -> dict[str, dict[str, float | str | None]]:
    """
    Axe "Contexte structural" -- DISTINCT de la conservation : le pLDDT
    mesure la confiance du MODÈLE PRÉDIT à cette position, pas l'importance
    évolutive ni l'effet d'une substitution. local_contact_count et le
    potentiel électrostatique n'ont pas d'interprétation par seuil établie
    (proxy géométrique simple / structure de référence uniquement) --
    interpretation=None, valeur brute affichée telle quelle.
    """
    if alphafold is None and electrostatic_potential_kt_e is None:
        return {}
    result: dict[str, dict[str, float | str | None]] = {}
    if alphafold is not None:
        result['plddt'] = {'raw': alphafold.plddt, 'interpretation': _interpret_plddt(alphafold.plddt)}
        if alphafold.local_contact_count is not None:
            result['local_contact_count'] = {'raw': alphafold.local_contact_count, 'interpretation': None}
    if electrostatic_potential_kt_e is not None:
        result['electrostatic_potential'] = {'raw': round(electrostatic_potential_kt_e, 2), 'interpretation': None}
    return result

def interpret_insilico_scores(gn: GnomadEvidence) -> dict[str, dict[str, float | str | None]]:
    """
    Structure prête pour l'UI (orchestration/tools.py, serving/dashboard.py) :
    {score: {"raw": valeur brute, "interpretation": texte ou None}}.

    SEULE source de vérité pour l'interprétation des scores in silico --
    réutilise exactement les mêmes fonctions _interpret_*() que celles qui
    alimentent déjà les EvidenceItem citables (cf. build_evidence_items
    ci-dessous, qui appelle désormais CETTE fonction plutôt que de
    dupliquer la logique de seuils). Le dashboard ne doit JAMAIS recalculer
    une interprétation ni connaître un seuil directement.

    Dict vide si gn.status != MATCHED (rien à interpréter) -- ne construit
    une entrée que pour les scores réellement disponibles, n'invente rien
    pour les absents.
    """
    result: dict[str, dict[str, float | str | None]] = {}
    if gn.status != GnomadMatchStatus.MATCHED:
        return result
    if gn.cadd is not None:
        text, direction = _interpret_cadd(gn.cadd)
        result['cadd'] = {'raw': gn.cadd, 'interpretation': text, 'direction': direction}
    if gn.revel is not None:
        text, direction = _interpret_revel(gn.revel)
        result['revel'] = {'raw': gn.revel, 'interpretation': text, 'direction': direction}
    if gn.spliceai is not None:
        text, direction = _interpret_spliceai(gn.spliceai)
        result['spliceai'] = {'raw': gn.spliceai, 'interpretation': text, 'direction': direction}
    if gn.pangolin is not None:
        result['pangolin'] = {'raw': gn.pangolin, 'interpretation': None, 'direction': ScoreDirection.INCONCLUSIVE}
    if gn.sift is not None:
        text, direction = _interpret_sift(gn.sift)
        result['sift'] = {'raw': gn.sift, 'interpretation': text, 'direction': direction}
    if gn.polyphen is not None:
        text, direction = _interpret_polyphen(gn.polyphen)
        result['polyphen'] = {'raw': gn.polyphen, 'interpretation': text, 'direction': direction}
    return result
