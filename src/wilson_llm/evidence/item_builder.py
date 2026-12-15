"""Build citable EvidenceItem objects and provenance."""

from __future__ import annotations

from datetime import date
from wilson_llm.domain import ConsequenceFlag, EvidenceGranularity, EvidenceItem, GnomadMatchStatus, IndependenceStatus, LiteratureAbstract, Provenance, ResidueContext, UniprotFeatureAnnotation, VariantEvidence
from wilson_llm.ingestion.uniprot import select_uniprot_feature
from wilson_llm.evidence.score_interpretation import interpret_conservation, interpret_insilico_scores, _interpret_consurf_grade, _interpret_plddt

_CLINVAR_URL_TEMPLATE = 'https://www.ncbi.nlm.nih.gov/clinvar/variation/{variation_id}/'

_GNOMAD_GENE_URL = 'https://gnomad.broadinstitute.org/gene/ENSG00000123191?dataset=gnomad_r4'

_GNOMAD_VERSION = 'v4.1.1'

_UNIPROT_ENTRY_URL = 'https://www.uniprot.org/uniprotkb/P35670/entry'

def _provenance(source_name: str, source_record_id: str, source_locator: str, source_version: str | None=None) -> Provenance:
    return Provenance(source_name=source_name, source_version=source_version, source_record_id=source_record_id, source_locator=source_locator, retrieved_at=date.today())

def build_evidence_items(variation_id: str, evidence: VariantEvidence) -> list[EvidenceItem]:
    """
    Transforme un VariantEvidence en EvidenceItem citables. Chaque item a un
    evidence_id stable de la forme "{source}:{variation_id}:{aspect}",
    directement citable par le LLM entre crochets (cf. prompts/answer_system.txt).
    """
    items: list[EvidenceItem] = []
    if evidence.clinvar:
        cv = evidence.clinvar
        accession = cv.source_row_ids[0] if cv.source_row_ids else variation_id
        clinvar_provenance = _provenance('ClinVar', accession, _CLINVAR_URL_TEMPLATE.format(variation_id=variation_id))
        items.append(EvidenceItem(evidence_id=f'clinvar:{variation_id}:classification', type='clinvar_classification', source='clinvar', value={'classification': cv.germline_classification, 'review_status': cv.review_status, 'last_evaluated': cv.last_evaluated}, granularity=EvidenceGranularity.VARIANT, provenance=clinvar_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=[]))
        consequence_caveats = []
        if cv.consequence_flag == ConsequenceFlag.MULTIPLE_TO_INVESTIGATE:
            consequence_caveats.append("Plusieurs conséquences moléculaires rapportées (ex. missense + intron) -- cause non investiguée, ne pas interpréter comme un effet d'épissage prouvé.")
        items.append(EvidenceItem(evidence_id=f'clinvar:{variation_id}:molecular_consequence', type='clinvar_molecular_consequence', source='clinvar', value=list(cv.molecular_consequence_raw), granularity=EvidenceGranularity.VARIANT, provenance=clinvar_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=consequence_caveats))
    if evidence.gnomad:
        gn = evidence.gnomad
        gnomad_provenance = _provenance('gnomAD', variation_id, _GNOMAD_GENE_URL, source_version=_GNOMAD_VERSION)
        if gn.status == GnomadMatchStatus.NOT_MATCHED_IN_CURRENT_DATASET:
            items.append(EvidenceItem(evidence_id=f'gnomad:{variation_id}:status', type='gnomad_population_frequency', source='gnomad', value=None, granularity=EvidenceGranularity.VARIANT, provenance=gnomad_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=["Variant non retrouvé dans l'extraction gnomAD actuelle -- ne signifie pas absence de la population réelle."]))
        else:
            frequency_value: dict[str, str | float | int] = {'af': gn.af, 'ac': gn.ac, 'an': gn.an, 'hom_count': gn.hom_count}
            if gn.groupmax_faf_population and gn.groupmax_faf is not None:
                frequency_value['groupmax_faf_population'] = gn.groupmax_faf_population
                frequency_value['groupmax_faf'] = gn.groupmax_faf
            if gn.filter_status:
                frequency_value['filter_status'] = gn.filter_status
            if gn.flags:
                frequency_value['flags'] = ', '.join(gn.flags)
            if gn.vep_consequence:
                frequency_value['vep_consequence'] = gn.vep_consequence
            if gn.data_source:
                frequency_value['data_source'] = gn.data_source
            if gn.filter_status_exomes:
                frequency_value['filter_status_exomes'] = gn.filter_status_exomes
            if gn.filter_status_genomes:
                frequency_value['filter_status_genomes'] = gn.filter_status_genomes
            items.append(EvidenceItem(evidence_id=f'gnomad:{variation_id}:frequency', type='gnomad_population_frequency', source='gnomad', value=frequency_value, granularity=EvidenceGranularity.VARIANT, provenance=gnomad_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=["filter_status brut ('Filters - joint'), interprétation qualité non encore tranchée -- ne pas présumer PASS = fiable à 100% sans contexte."] if gn.filter_status else []))
            insilico_structured = interpret_insilico_scores(gn)
            _MISSENSE_KEYS = ('cadd', 'revel', 'sift', 'polyphen')
            _SPLICING_KEYS = ('spliceai', 'pangolin')

            def _flatten(keys: tuple[str, ...]) -> dict[str, str | float]:
                flat: dict[str, str | float] = {}
                for score_name in keys:
                    data = insilico_structured.get(score_name)
                    if data is None:
                        continue
                    flat[score_name] = data['raw']
                    if data['interpretation'] is not None:
                        flat[f'{score_name}_interpretation'] = data['interpretation']
                return flat
            flat_missense = _flatten(_MISSENSE_KEYS)
            if flat_missense:
                items.append(EvidenceItem(evidence_id=f'gnomad:{variation_id}:missense_scores', type='gnomad_missense_scores', source='gnomad', value=flat_missense, granularity=EvidenceGranularity.VARIANT, provenance=gnomad_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=['Prédictions in silico, pas des mesures expérimentales directes.', "Les champs '*_interpretation' sont calculés déterministiquement à partir de seuils usuels, PAS générés par le LLM -- à citer/reprendre tels quels plutôt que réinterprétés."]))
            flat_splicing = _flatten(_SPLICING_KEYS)
            if flat_splicing:
                items.append(EvidenceItem(evidence_id=f'gnomad:{variation_id}:splicing_scores', type='gnomad_splicing_scores', source='gnomad', value=flat_splicing, granularity=EvidenceGranularity.VARIANT, provenance=gnomad_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=['Prédictions in silico, pas des mesures expérimentales directes.', "Pangolin n'a pas de seuil interprété (aucune convention suffisamment établie/vérifiée) -- valeur brute seule."]))
            conservation_structured = interpret_conservation(gn)
            if conservation_structured:
                flat_conservation: dict[str, str | float] = {}
                for score_name, data in conservation_structured.items():
                    flat_conservation[score_name] = data['raw']
                    if data['interpretation'] is not None:
                        flat_conservation[f'{score_name}_interpretation'] = data['interpretation']
                items.append(EvidenceItem(evidence_id=f'gnomad:{variation_id}:conservation', type='gnomad_conservation', source='gnomad', value=flat_conservation, granularity=EvidenceGranularity.VARIANT, provenance=gnomad_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=['La conservation suggère une importance fonctionnelle de la position, mais ne démontre pas à elle seule la pathogénicité de cette substitution.']))
    if evidence.uniprot_curated:
        uc = evidence.uniprot_curated
        uniprot_provenance = _provenance('UniProt', variation_id, _UNIPROT_ENTRY_URL)
        uniprot_value: dict[str, str] = {'wild_type': uc.wild_type, 'mutated_type': uc.mutated_type}
        for xref_name, xref_ids in uc.xrefs.items():
            uniprot_value[f'xref_{xref_name.lower()}'] = ', '.join(xref_ids)
        items.append(EvidenceItem(evidence_id=f'uniprot:{variation_id}:curated_variant', type='uniprot_curated_variant', source='uniprot', value=uniprot_value, granularity=EvidenceGranularity.VARIANT, provenance=uniprot_provenance, independence_status=uc.independence_status, independence_source=uc.independence_source, caveats=['UniProt agrège des références ClinVar/ClinGen/dbSNP -- pas une source indépendante de la classification clinique.']))
        if uc.pubmed_refs:
            literature_value = {'pubmed_ref_count': len(uc.pubmed_refs), 'pubmed_ref_experimental_count': len(uc.pubmed_refs_experimental)}
            items.append(EvidenceItem(evidence_id=f'uniprot:{variation_id}:literature_seeds', type='uniprot_literature_seeds', source='uniprot', value=literature_value, granularity=EvidenceGranularity.VARIANT, provenance=uniprot_provenance, independence_status=uc.independence_status, independence_source=uc.independence_source, caveats=["Volume bibliographique associé au variant -- identifiants seuls, aucun contenu d'article récupéré ou lu par ce système. Ce nombre n'est PAS une mesure de robustesse scientifique : plusieurs références peuvent reprendre la même observation, et une seule étude expérimentale solide peut valoir plus que de nombreuses citations indirectes. pubmed_ref_experimental_count = sous-ensemble marqué preuve expérimentale (ECO:0000269) par opposition à une simple information importée (ECO:0000313) -- une distinction de TYPE de preuve, pas de poids scientifique. Ne jamais citer le contenu de ces articles sans l'avoir réellement consulté."]))
    if evidence.physicochemistry:
        pc = evidence.physicochemistry
        physicochem_provenance = _provenance('Grantham 1974 / Kyte-Doolittle 1982 / BLOSUM62 (Henikoff & Henikoff 1992) / ExPASy', variation_id, 'https://doi.org/10.1126/science.185.4154.862')
        items.append(EvidenceItem(evidence_id=f'physicochem:{variation_id}:substitution', type='physicochemical_change', source='reference_tables', value={'wild_type': pc.wild_type.code_three_letter, 'mutant': pc.mutant.code_three_letter, 'mass_delta_da': round(pc.mass_delta_da, 1), 'volume_delta_a3': round(pc.volume_delta_a3, 1), 'hydrophobicity_delta_kd': round(pc.hydrophobicity_delta_kd, 1), 'charge_delta': pc.charge_delta, 'polarity_changed': pc.polarity_changed, 'aromaticity_changed': pc.aromaticity_changed, 'grantham_distance': round(pc.grantham_distance, 1), 'blosum62_score': pc.blosum62_score}, granularity=EvidenceGranularity.VARIANT, provenance=physicochem_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=["Constat physico-chimique (ce qui change), PAS une conclusion sur l'effet fonctionnel -- une substitution qui change fortement le volume/la charge n'implique pas automatiquement une perturbation de la fonction protéique. Valeurs de tables de référence publiées, jamais calculées/estimées par ce système."]))
    return items

def build_literature_evidence_items(variation_id: str, abstracts: dict[str, 'LiteratureAbstract']) -> list[EvidenceItem]:
    """
    UN EvidenceItem par abstract réellement récupéré -- PAS un simple
    décompte (cf. uniprot:{vid}:literature_seeds, qui reste séparé et
    continue d'exister pour le décompte total). independence_status=PRIMARY
    ici, PAS CROSS_REFERENCED : le PMID a pu être découvert via UniProt,
    mais l'abstract est récupéré DIRECTEMENT depuis PubMed -- source
    primaire du contenu, indépendamment de la manière dont on a trouvé sa
    référence (cf. directive de session : "les références croisées
    provenant d'UniProt ne doivent pas automatiquement être considérées
    comme des preuves indépendantes" -- ceci s'applique à la référence
    elle-même, pas au contenu une fois effectivement lu à la source).
    """
    items: list[EvidenceItem] = []
    for pmid, abstract in abstracts.items():
        provenance = _provenance('PubMed (NCBI E-utilities)', pmid, f'https://pubmed.ncbi.nlm.nih.gov/{pmid}/')
        value: dict[str, str | int] = {'title': abstract.title, 'content_type': abstract.content_type}
        if abstract.journal:
            value['journal'] = abstract.journal
        if abstract.publication_year:
            value['publication_year'] = abstract.publication_year
        if abstract.first_author:
            value['first_author'] = abstract.first_author
        if abstract.abstract_text:
            value['abstract_text'] = abstract.abstract_text
        items.append(EvidenceItem(evidence_id=f'literature:{variation_id}:pmid_{pmid}', type='literature_abstract', source='pubmed', value=value, granularity=EvidenceGranularity.VARIANT, provenance=provenance, independence_status=IndependenceStatus.PRIMARY, caveats=["RÉSUMÉ (abstract) uniquement -- le texte intégral de l'article n'a jamais été récupéré ni lu par ce système. Ne jamais présenter cet EvidenceItem comme une lecture complète de l'article."]))
    return items

def build_domain_evidence_items(variation_id: str, position: int, annotations: list[UniprotFeatureAnnotation]) -> list[EvidenceItem]:
    """
    UN EvidenceItem par feature fonctionnelle UniProt couvrant CETTE
    position -- granularité RESIDUE (dépend de la position, pas de la
    substitution précise), même famille que ConSurf/AlphaFold/électrostatique.
    """
    items: list[EvidenceItem] = []
    covering = [a for a in annotations if a.begin <= position <= a.end]
    for ann in covering:
        provenance = _provenance('UniProt (EBI Proteins API)', f'position_{position}', 'https://www.ebi.ac.uk/proteins/api/doc/')
        items.append(EvidenceItem(evidence_id=f'uniprot_domain:{variation_id}:{ann.feature_type}_{ann.begin}_{ann.end}', type='uniprot_functional_annotation', source='uniprot', value={'feature_type': ann.feature_type, 'name': ann.name, 'begin': ann.begin, 'end': ann.end}, granularity=EvidenceGranularity.RESIDUE, provenance=provenance, independence_status=IndependenceStatus.PRIMARY, caveats=[]))
    return items

def build_residue_evidence_items(variation_id: str, residue_context: ResidueContext | None) -> list[EvidenceItem]:
    """
    EvidenceItem pour le contexte du RÉSIDU (ConSurf, AlphaFold) -- fonction
    SÉPARÉE de build_evidence_items() car ResidueContext est joint par
    POSITION protéique, pas par variant (cf. evidence/builder.py,
    build_residue_context()) : une même position peut en principe concerner
    plusieurs substitutions différentes. Provenance jamais mélangée avec
    ClinVar/gnomAD/UniProt (source="consurf"/"alphafold" dédiés).
    Granularité RESIDUE (pas VARIANT) -- dépend de la position seule, pas de
    l'acide aminé muté précis (cf. domain/models.py, EvidenceGranularity).
    """
    if residue_context is None:
        return []
    items: list[EvidenceItem] = []
    position = residue_context.position
    if residue_context.consurf:
        cs = residue_context.consurf
        consurf_provenance = _provenance('ConSurf', f'position_{position}', 'https://consurf.tau.ac.il/')
        consurf_value: dict[str, str | int | float] = {'grade': cs.grade, 'grade_interpretation': _interpret_consurf_grade(cs.grade), 'buried_exposed': cs.buried_exposed, 'functional_structural': cs.functional_structural}
        if cs.confidence_low is not None and cs.confidence_high is not None:
            consurf_value['confidence_interval'] = f'{cs.confidence_low:.3g} à {cs.confidence_high:.3g}'
        if cs.msa_coverage is not None:
            consurf_value['msa_coverage_pct'] = round(cs.msa_coverage * 100, 1)
        if cs.residue_variety:
            consurf_value['residue_variety'] = cs.residue_variety
        items.append(EvidenceItem(evidence_id=f'consurf:{variation_id}:conservation', type='consurf_conservation', source='consurf', value=consurf_value, granularity=EvidenceGranularity.RESIDUE, provenance=consurf_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=['La conservation suggère une importance fonctionnelle de la position, mais ne démontre pas à elle seule la pathogénicité de cette substitution.']))
    if residue_context.alphafold:
        af = residue_context.alphafold
        alphafold_provenance = _provenance('AlphaFold', f'position_{position}', 'https://alphafold.ebi.ac.uk/entry/P35670')
        alphafold_value: dict[str, str | int | float] = {'plddt': af.plddt, 'plddt_interpretation': _interpret_plddt(af.plddt)}
        alphafold_caveats = ['pLDDT mesure la confiance du MODÈLE PRÉDIT par ordinateur, pas une propriété biologique mesurée expérimentalement -- pas une structure cristallographique résolue.']
        if af.local_contact_count is not None:
            alphafold_value['local_contact_count'] = af.local_contact_count
            alphafold_caveats.append("local_contact_count = nombre de Cα d'autres résidus dans un rayon de 8 Å -- proxy simple de densité de tassement local, PAS un calcul de surface accessible au solvant (SASA) rigoureux.")
        items.append(EvidenceItem(evidence_id=f'alphafold:{variation_id}:structure', type='alphafold_structure', source='alphafold', value=alphafold_value, granularity=EvidenceGranularity.RESIDUE, provenance=alphafold_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=alphafold_caveats))
    if residue_context.electrostatic_potential_kt_e is not None:
        electrostatic_provenance = _provenance('APBS (grille de référence)', f'position_{position}', 'https://doi.org/10.1093/nar/gkh381')
        items.append(EvidenceItem(evidence_id=f'electrostatics:{variation_id}:local_potential', type='electrostatic_potential', source='apbs', value={'potential_kt_e': round(residue_context.electrostatic_potential_kt_e, 2)}, granularity=EvidenceGranularity.RESIDUE, provenance=electrostatic_provenance, independence_status=IndependenceStatus.PRIMARY, caveats=["Potentiel électrostatique au Cα de la position, calculé sur la structure de RÉFÉRENCE (wild-type) uniquement -- AUCUN calcul mutant disponible. Décrit l'environnement électrostatique de la POSITION, jamais l'effet électrostatique de cette substitution précise."]))
    return items
