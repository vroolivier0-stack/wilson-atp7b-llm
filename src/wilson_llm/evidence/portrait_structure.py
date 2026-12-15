"""Translate stop-gain, localization and structural context."""

from __future__ import annotations

from wilson_llm.domain import AlphafoldStructural, ClinVarEvidence, EvidenceItem, FunctionalAnnotationDisplay, InfoPanel, PortraitSection, SourceReference, UniprotFeatureAnnotation
from wilson_llm.evidence.score_interpretation import PLDDT_HIGH_THRESHOLD, PLDDT_MEDIUM_THRESHOLD, PLDDT_LOW_THRESHOLD
from wilson_llm.evidence.portrait_observations import _provenance_url

def _topology_side(name: str | None) -> str:
    """Traduit le côté d'un domaine topologique UniProt (Cytoplasmic, Lumenal...)."""
    label = (name or '').lower()
    if 'cytoplasmic' in label:
        return 'du côté cytoplasmique de la membrane (dans le cytoplasme)'
    if 'lumenal' in label or 'luminal' in label:
        return "du côté luminal de la membrane (à l'intérieur du compartiment membranaire)"
    if 'extracellular' in label:
        return 'du côté extracellulaire de la membrane'
    return f'du côté « {name} » de la membrane' if name else 'au contact de la membrane'


_TOPOLOGY_FR = {'TRANSMEM': 'une région de la protéine qui traverse la membrane', 'TOPO_DOM': 'une région située {side}', 'DOMAIN': 'un domaine fonctionnel connu de la protéine ({name})', 'REGION': 'une région particulière de la protéine ({name})', 'ACT_SITE': "le site actif de l'enzyme -- le résidu directement impliqué dans la réaction catalytique", 'BINDING': 'un site de liaison à un cofacteur ({name})'}

def build_stop_gain_section(identity_label: str, position: int | None, clinvar: ClinVarEvidence | None, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    """Portrait moléculaire d'un stop-gain : aucun faux calcul physico-chimique sur '*'."""
    consequences = {c.strip().lower().replace('_', ' ') for c in (clinvar.molecular_consequence_raw if clinvar else [])}
    is_stop = any((c in {'stop gained', 'nonsense', 'nonsense variant'} for c in consequences)) or identity_label.endswith('*') or identity_label.endswith('Ter')
    if not is_stop:
        return None
    where = f' à la position {position}' if position is not None else ''
    statement = f"Cette mutation introduit un codon stop prématuré{where} ({identity_label}) : elle ne correspond pas au remplacement d'un acide aminé par un autre, mais à un arrêt prématuré de la traduction."
    info = InfoPanel(title='Que signifie un gain de codon stop ?', body="Un stop-gain transforme un codon codant en codon d'arrêt. Les propriétés de masse, volume, charge, polarité ou hydrophobicité d'un acide aminé mutant ne sont donc pas calculables : il n'existe pas de nouveau résidu standard à comparer. La conséquence finale sur le transcrit et la quantité de protéine (par exemple dégradation du transcrit) n'est pas déduite ici sans preuve spécifique.")
    clin_item = next((i for i in evidence_items if i.type == 'clinvar_molecular_consequence'), None)
    sources = []
    if clin_item:
        sources.append(SourceReference(evidence_id=clin_item.evidence_id, label='ClinVar', result_summary=f'Conséquence protéique : {identity_label}', external_url=_provenance_url(clin_item)))
    section = PortraitSection(section_id='physicochemistry', title='Que change cette mutation dans la protéine ?', biological_statement=statement, info_panels=[info], visual_data={'variant_effect': 'stop_gained', 'protein_position': position or 0})
    return (section, sources)

def build_localization_section(position: int, annotations: list[UniprotFeatureAnnotation], evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    covering = [a for a in annotations if a.begin <= position <= a.end]
    if not covering:
        return None
    priority = ['ACT_SITE', 'BINDING', 'DOMAIN', 'REGION', 'TRANSMEM', 'TOPO_DOM']
    covering_sorted = sorted(covering, key=lambda a: priority.index(a.feature_type) if a.feature_type in priority else len(priority))
    primary = covering_sorted[0]
    template = _TOPOLOGY_FR.get(primary.feature_type)
    if template is None:
        statement = f'Cette position est annotée comme "{primary.name}" dans les sources disponibles.'
    elif '{side}' in template:
        side = _topology_side(primary.name)
        statement = f'Cette position se trouve dans {template.format(side=side)}.'
    elif '{name}' in template:
        statement = f'Cette position se trouve dans {template.format(name=primary.name)}.'
    else:
        statement = f'Cette position se trouve dans {template}.'
    if len(covering_sorted) > 1:
        others = ', '.join((f'{a.feature_type}' for a in covering_sorted[1:]))
        statement += f" D'autres annotations couvrent également cette position ({others})."
    info = InfoPanel(title='Pourquoi la localisation est-elle importante ?', body="La fonction d'un résidu dépend en partie de son environnement dans la protéine. La localisation seule ne démontre pas l'effet de la mutation.")
    domain_items = [i for i in evidence_items if i.type == 'uniprot_functional_annotation']
    sources = []
    for ann in covering_sorted:
        matching_item = next((i for i in domain_items if f'{ann.feature_type}_{ann.begin}_{ann.end}' in i.evidence_id), None)
        if matching_item:
            name_part = f' ({ann.name})' if ann.name and ann.name != ann.feature_type else ''
            sources.append(SourceReference(evidence_id=matching_item.evidence_id, label='UniProt (topologie)', result_summary=f'{ann.feature_type}, résidus {ann.begin}-{ann.end}{name_part}', external_url=_provenance_url(matching_item)))
    functional_annotations = [FunctionalAnnotationDisplay(feature_type=a.feature_type, name=a.name or a.feature_type, begin=a.begin, end=a.end) for a in covering_sorted]
    section = PortraitSection(section_id='localization', title='Où cette mutation se situe-t-elle dans la protéine ?', biological_statement=statement, info_panels=[info], visual_data={'position': position}, functional_annotations=functional_annotations)
    return (section, sources)

def build_structure_section(alphafold: AlphafoldStructural | None, electrostatic_kt_e: float | None, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    if alphafold is None and electrostatic_kt_e is None:
        return None
    statements = []
    info_panels = []
    sources = []
    visual_data: dict = {}
    if alphafold is not None:
        if alphafold.plddt > PLDDT_HIGH_THRESHOLD:
            confidence_word = 'très fiable'
        elif alphafold.plddt > PLDDT_MEDIUM_THRESHOLD:
            confidence_word = 'relativement fiable'
        elif alphafold.plddt > PLDDT_LOW_THRESHOLD:
            confidence_word = 'peu fiable'
        else:
            confidence_word = 'très peu fiable'
        statements.append(f'La géométrie structurale prédite à cette position est jugée {confidence_word} par le modèle.')
        info_panels.append(InfoPanel(title='Fiabilité structurale', body=f"Indique la confiance du modèle de prédiction dans sa propre estimation locale (pLDDT). Échelle 0-100. Pour cette position : {alphafold.plddt:.2f}/100.\n\nElle ne mesure ni la pathogénicité du variant, ni la stabilité de la protéine mutante. Pour évaluer le positionnement relatif de régions éloignées dans la séquence, la documentation AlphaFold recommande aussi de considérer le PAE (erreur d'alignement prédite), non disponible dans ce projet."))
        af_item = next((i for i in evidence_items if i.type == 'alphafold_structure'), None)
        if af_item:
            sources.append(SourceReference(evidence_id=af_item.evidence_id, label='AlphaFold', result_summary=f'pLDDT {alphafold.plddt:.2f}/100', external_url=_provenance_url(af_item)))
        visual_data['plddt'] = alphafold.plddt
        if alphafold.local_contact_count is not None:
            statements.append('Plusieurs résidus se trouvent à proximité immédiate de cette position dans le modèle structural.')
            info_panels.append(InfoPanel(title='Voisinage structural', body=f'{alphafold.local_contact_count} résidus dans un rayon de 8 Å du résidu concerné. Proxy géométrique simple (comptage de Cα dans une sphère), pas un calcul de surface accessible au solvant, et pas une mesure de fiabilité -- cette donnée est indépendante du pLDDT ci-dessus, les deux ne doivent pas être combinées en une seule conclusion.'))
            visual_data['local_contact_count'] = alphafold.local_contact_count
    if electrostatic_kt_e is not None:
        statements.append("L'environnement électrique local de la protéine de référence a été caractérisé à cette position. L'effet propre de la mutation sur cet environnement n'a pas été calculé -- cela nécessiterait une structure mutante distincte, non disponible dans ce projet.")
        info_panels.append(InfoPanel(title='Potentiel électrostatique', body=f"Valeur calculée : {electrostatic_kt_e:+.2f} kT/e, sur la protéine non mutée uniquement. Aucun seuil qualitatif n'est appliqué faute de référence établie pour ce projet."))
        electro_item = next((i for i in evidence_items if i.type == 'electrostatic_potential'), None)
        if electro_item:
            sources.append(SourceReference(evidence_id=electro_item.evidence_id, label='APBS (structure de référence)', result_summary=f'{electrostatic_kt_e:+.2f} kT/e', external_url=_provenance_url(electro_item)))
        visual_data['electrostatic_potential_kt_e'] = electrostatic_kt_e
    section = PortraitSection(section_id='structure', title='Environnement structural de cette position', biological_statement=' '.join(statements), info_panels=info_panels, visual_data=visual_data)
    return (section, sources)
