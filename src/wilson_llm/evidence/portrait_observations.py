"""Translate clinical and population evidence."""

from __future__ import annotations

from wilson_llm.domain import ClinVarEvidence, ConsequenceFlag, EvidenceItem, GnomadEvidence, GnomadMatchStatus, InfoPanel, PopulationDisplay, PortraitSection, SourceReference

_CLASSIFICATION_FR = {'Pathogenic/Likely pathogenic': 'Pathogène / probablement pathogène', 'Likely pathogenic': 'Probablement pathogène', 'Pathogenic': 'Pathogène'}

_REVIEW_STATUS_FR = {'criteria provided, multiple submitters, no conflicts': 'Plusieurs laboratoires ont classé ce variant de façon concordante, sans conflit signalé.', 'criteria provided, single submitter': 'Un laboratoire a classé ce variant selon des critères spécifiés.'}

_POPULATION_CODE_FR = {'African/African American': 'africaine/afro-américaine', 'Admixed American': 'des Amériques (ascendance mixte)', 'Ashkenazi Jewish': 'juive ashkénaze', 'East Asian': 'est-asiatique', 'European (Finnish)': 'européenne (finlandaise)', 'Middle Eastern': 'moyen-orientale', 'European (non-Finnish)': 'européenne (non finlandaise)', 'Amish': 'amish', 'South Asian': 'sud-asiatique', 'Remaining': 'autre/non classée'}

_POPULATION_GROUP_ORDER = ['African/African American', 'Admixed American', 'Ashkenazi Jewish', 'East Asian', 'European (Finnish)', 'Middle Eastern', 'European (non-Finnish)', 'Amish', 'South Asian', 'Remaining']

_VARIANT_TYPE_FR = {'single nucleotide variant': "un changement d'une seule lettre du code génétique (substitution ponctuelle)"}

def _provenance_url(item: EvidenceItem) -> str | None:
    loc = item.provenance.source_locator
    return loc if loc and loc.startswith('http') else None

def build_clinical_section(clinvar: ClinVarEvidence | None, gnomad: GnomadEvidence | None, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, str, list[SourceReference]] | None:
    """Retourne (section, classification_fr, sources)."""
    if clinvar is None or not clinvar.germline_classification:
        return None
    statement = _REVIEW_STATUS_FR.get(clinvar.review_status or '', f'Statut de revue rapporté : {clinvar.review_status}' if clinvar.review_status else 'Statut de revue non disponible.')
    info_body = 'Cette base agrège les interprétations soumises par différents laboratoires. Une évaluation récente n\'est pas plus "vraie" qu\'une évaluation ancienne -- juste plus récemment vérifiée.'
    if clinvar.molecular_consequence_raw:
        info_body += f"\n\nConséquence moléculaire rapportée : {', '.join(clinvar.molecular_consequence_raw)}."
        if clinvar.consequence_flag == ConsequenceFlag.MULTIPLE_TO_INVESTIGATE:
            info_body += " Plusieurs conséquences moléculaires sont rapportées pour ce variant -- la cause de cette pluralité n'a pas été investiguée, ce n'est pas en soi la preuve d'un effet d'épissage."
    if clinvar.variant_type:
        variant_type_fr = _VARIANT_TYPE_FR.get(clinvar.variant_type, clinvar.variant_type)
        info_body += f'\n\nType de variant : {variant_type_fr}.'
    info_panels = [InfoPanel(title='Comment lire cette classification ?', body=info_body)]
    vep_consequence = None
    if gnomad is not None and gnomad.status == GnomadMatchStatus.MATCHED:
        vep_consequence = gnomad.vep_consequence
    if vep_consequence:
        info_panels.append(InfoPanel(title='Annotation moléculaire complémentaire (VEP)', body=f'Le pipeline VEP associé aux données gnomAD rapporte : {vep_consequence}. Cette annotation est conservée comme vérification biologique complémentaire ; elle ne remplace pas la conséquence moléculaire ClinVar et une divergence entre les deux doit être montrée, pas résolue automatiquement.'))
    clinvar_item = next((i for i in evidence_items if i.type == 'clinvar_classification'), None)
    sources = []
    if clinvar_item:
        sources.append(SourceReference(evidence_id=clinvar_item.evidence_id, label='ClinVar', result_summary=clinvar.review_status or '', external_url=_provenance_url(clinvar_item)))
    classification_fr = _CLASSIFICATION_FR.get(clinvar.germline_classification, clinvar.germline_classification)
    section = PortraitSection(section_id='clinical', title="Que rapporte l'évaluation clinique humaine ?", biological_statement=statement, info_panels=info_panels, visual_data={key: value for key, value in {'last_evaluated': clinvar.last_evaluated, 'molecular_consequence': clinvar.molecular_consequence_raw, 'variant_type': clinvar.variant_type, 'vep_consequence': vep_consequence}.items() if value not in (None, '', [])})
    return (section, classification_fr, sources)

def build_population_section(gnomad: GnomadEvidence | None, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    if gnomad is None:
        return None
    if gnomad.status != GnomadMatchStatus.MATCHED:
        statement = "Ce variant n'a pas été retrouvé dans l'extraction gnomAD actuelle de ce projet. Cela ne signifie pas qu'il est absent de la population réelle -- seulement qu'il n'apparaît pas dans les données actuellement disponibles ici."
        info = InfoPanel(title="Pourquoi cette absence n'est-elle pas concluante ?", body="gnomAD ne couvre qu'un sous-ensemble de la population humaine, avec une profondeur de séquençage variable selon les régions du génome. L'absence d'un variant dans cette extraction peut refléter une rareté réelle, une couverture insuffisante à cette position, ou une limite de l'extraction utilisée par ce projet.")
        section = PortraitSection(section_id='population', title='Ce variant est-il observé dans la population ?', biological_statement=statement, info_panels=[info])
        return (section, [])
    if gnomad.ac is None or gnomad.an is None:
        return None
    allele_millions = gnomad.an / 1000000
    statement = f"Le variant a été observé {gnomad.ac} fois parmi environ {allele_millions:.2f} million d'allèles analysés."
    top_population = None
    if gnomad.population_frequencies:
        non_zero = {k: v for k, v in gnomad.population_frequencies.items() if v and v > 0}
        if non_zero:
            top_population = max(non_zero.items(), key=lambda kv: kv[1])[0]
    if top_population:
        pop_fr = _POPULATION_CODE_FR.get(top_population, top_population)
        statement += f' La fréquence la plus élevée parmi les populations représentées dans ces données est observée dans le groupe {pop_fr}.'
    if gnomad.hom_count is not None:
        statement += " Aucun porteur avec deux copies du variant n'a été rapporté." if gnomad.hom_count == 0 else f' {gnomad.hom_count} porteur(s) avec deux copies du variant rapporté(s).'
    info_body = "Cette estimation provient d'un grand ensemble de données de séquençage humain. Le nombre d'allèles analysés varie selon les positions du génome ; l'absence d'un variant dans ces données ne signifie pas qu'il n'existe pas dans la population réelle.\n\nCette phrase compare des FRÉQUENCES relatives entre populations, pas des effectifs absolus d'observation -- une population avec moins d'individus séquencés peut afficher une fréquence plus élevée sans que le variant y soit observé un plus grand nombre de fois."
    if gnomad.groupmax_faf_population and gnomad.groupmax_faf is not None:
        info_body += f'\n\nFréquence maximale filtrée (GroupMax FAF -- un concept statistique distinct, utilisé pour des seuils cliniques de filtrage, pas une mesure de "population principale") : groupe {gnomad.groupmax_faf_population}, {gnomad.groupmax_faf:.2e}.'
    freq_item = next((i for i in evidence_items if i.type == 'gnomad_population_frequency'), None)
    sources = []
    if freq_item:
        sources.append(SourceReference(evidence_id=freq_item.evidence_id, label='gnomAD v4.1.1', result_summary=f'AC={gnomad.ac}, AN={gnomad.an}', external_url=_provenance_url(freq_item)))
    visual_data = {'population_frequencies': dict(gnomad.population_frequencies)} if gnomad.population_frequencies else {}
    population_rows: list[PopulationDisplay] = []
    observations = gnomad.population_observations or {}
    for key in _POPULATION_GROUP_ORDER:
        obs = observations.get(key)
        frequency = obs.frequency if obs is not None else gnomad.population_frequencies.get(key)
        population_rows.append(PopulationDisplay(key=key, label=_POPULATION_CODE_FR.get(key, key), allele_count=obs.allele_count if obs is not None else None, allele_number=obs.allele_number if obs is not None else None, frequency=frequency, per_million=frequency * 1000000 if frequency is not None else None))
    section = PortraitSection(section_id='population', title='Ce variant est-il observé dans la population ?', biological_statement=statement, info_panels=[InfoPanel(title='Population de référence', body=info_body)], visual_data=visual_data, population_rows=population_rows)
    return (section, sources)
