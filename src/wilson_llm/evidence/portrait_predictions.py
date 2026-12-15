"""Translate protein-effect and splicing predictions."""

from __future__ import annotations

from wilson_llm.domain import EvidenceItem, GnomadEvidence, InfoPanel, PortraitSection, PredictorDisplay, SourceReference
from wilson_llm.evidence.score_interpretation import ScoreDirection, interpret_insilico_scores
from wilson_llm.evidence.portrait_observations import _provenance_url

_PREDICTOR_LABELS = {'cadd': 'Priorisation globale du potentiel délétère', 'revel': "Effet prédit d'une substitution faux-sens", 'sift': "Tolérance du remplacement d'acide aminé", 'polyphen': 'Impact potentiel sur structure/fonction'}

def build_protein_prediction_section(insilico_scores: dict, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    rows = []
    favors_count = 0
    does_not_favor_count = 0
    inconclusive_count = 0
    for key, label in _PREDICTOR_LABELS.items():
        data = insilico_scores.get(key)
        if data is None:
            continue
        direction = data.get('direction')
        if direction is None:
            continue
        if direction == ScoreDirection.FAVORS_EFFECT:
            favors_count += 1
        elif direction == ScoreDirection.DOES_NOT_FAVOR_EFFECT:
            does_not_favor_count += 1
        else:
            inconclusive_count += 1
        rows.append((label, data.get('interpretation'), key, direction))
    if not rows:
        return None
    total = len(rows)
    if favors_count == total:
        statement = 'Plusieurs modèles attribuent à cette substitution des caractéristiques compatibles avec un effet défavorable sur la protéine.'
    elif does_not_favor_count == total:
        statement = "Les modèles disponibles n'attribuent pas à cette substitution de caractéristiques particulièrement inhabituelles pour la protéine."
    elif favors_count == 0 and does_not_favor_count == 0:
        statement = "Les modèles disponibles ne permettent pas de conclure clairement dans un sens ou dans l'autre pour cette substitution."
    else:
        parts = []
        if favors_count:
            parts.append(f"{favors_count} donne{('nt' if favors_count > 1 else '')} un signal défavorable")
        if does_not_favor_count:
            parts.append(f"{does_not_favor_count} ne va{('' if does_not_favor_count == 1 else 'nt')} pas dans ce sens")
        if inconclusive_count:
            parts.append(f"{inconclusive_count} reste{('nt' if inconclusive_count > 1 else '')} intermédiaire{('s' if inconclusive_count > 1 else '')}")
        statement = f'Sur les {total} modèles disponibles : ' + ', '.join(parts) + '.'
    info_panels = [InfoPanel(title='Ce sont des approches distinctes, pas des preuves indépendantes', body='Ce sont des prédicteurs distincts, pas des preuves indépendantes les unes des autres : ils peuvent partager des données ou des principes sous-jacents.')]
    for label, interpretation, key, direction in rows:
        if interpretation:
            info_panels.append(InfoPanel(title=label, body=interpretation))
    sources = []
    missense_item = next((i for i in evidence_items if i.type == 'gnomad_missense_scores'), None)
    if missense_item:
        summary_parts = [f"{k.upper()} {insilico_scores[k]['raw']}" for _, _, k, _ in rows]
        sources.append(SourceReference(evidence_id=missense_item.evidence_id, label='Prédicteurs computationnels', result_summary=', '.join(summary_parts), external_url=_provenance_url(missense_item)))
    predictors = [PredictorDisplay(key=key, label=label, raw=insilico_scores[key]['raw'], interpretation=interpretation, direction=direction.value) for label, interpretation, key, direction in rows]
    section = PortraitSection(section_id='protein_prediction', title='Les modèles prédisent-ils une perturbation de la protéine ?', biological_statement=statement, info_panels=info_panels, predictors=predictors)
    return (section, sources)

def build_splicing_section(insilico_scores: dict, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    spliceai = insilico_scores.get('spliceai')
    pangolin = insilico_scores.get('pangolin')
    if spliceai is None and pangolin is None:
        return None
    spliceai_direction = spliceai.get('direction') if spliceai else None
    if spliceai_direction == ScoreDirection.FAVORS_EFFECT:
        statement = "Les modèles disponibles détectent un signal marqué en faveur d'une perturbation possible de l'épissage de l'ARN."
    elif spliceai_direction == ScoreDirection.DOES_NOT_FAVOR_EFFECT:
        statement = "Les modèles disponibles ne détectent pas de signal marqué en faveur d'une perturbation de l'épissage de l'ARN."
    elif spliceai_direction == ScoreDirection.INCONCLUSIVE:
        statement = "Les modèles disponibles détectent un signal limite pour l'épissage de l'ARN, ni clairement marqué ni clairement absent."
    else:
        statement = "Les données disponibles ne permettent pas une interprétation catégorielle de l'effet sur l'épissage pour ce variant."
    info_panels = [InfoPanel(title='Ce que cela ne permet pas de conclure', body="L'absence de signal marqué ne démontre pas une absence d'effet -- seulement qu'aucun signal marqué n'a été détecté par les méthodes interprétables disponibles.")]
    if spliceai and spliceai.get('interpretation'):
        info_panels.append(InfoPanel(title='SpliceAI', body=spliceai['interpretation']))
    if pangolin:
        info_panels.append(InfoPanel(title='Pangolin', body=f"Valeur brute : {pangolin['raw']}. Aucun seuil d'interprétation n'est appliqué ici, faute de convention suffisamment établie et vérifiée -- cette valeur ne contribue donc PAS à la phrase ci-dessus."))
    sources = []
    splicing_item = next((i for i in evidence_items if i.type == 'gnomad_splicing_scores'), None)
    if splicing_item:
        parts = []
        if spliceai:
            parts.append(f"SpliceAI {spliceai['raw']}")
        if pangolin:
            parts.append(f"Pangolin {pangolin['raw']} (non interprété)")
        sources.append(SourceReference(evidence_id=splicing_item.evidence_id, label="Prédicteurs d'épissage", result_summary=', '.join(parts), external_url=_provenance_url(splicing_item)))
    visual_data = {}
    if spliceai:
        visual_data['spliceai'] = spliceai['raw']
    if pangolin:
        visual_data['pangolin'] = pangolin['raw']
    section = PortraitSection(section_id='splicing', title="Un effet sur l'épissage est-il prédit ?", biological_statement=statement, info_panels=info_panels, visual_data=visual_data)
    return (section, sources)
