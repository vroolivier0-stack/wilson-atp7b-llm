"""Build source-level VariantEvidence from parsed source rows."""

from __future__ import annotations

from wilson_llm.domain import ClinVarEvidence, ConsequenceFlag, GnomadEvidence, GnomadMatchStatus, PhysicochemicalChange, PopulationObservation, UniprotCuratedVariant, VariantEvidence, VariantIdentity
from wilson_llm.evidence.physicochemistry import build_physicochemical_change
from wilson_llm.evidence.residue_builder import _three_to_one_letter
from wilson_llm.ingestion.uniprot import build_uniprot_curated_variant, select_uniprot_feature

_POPULATION_GROUPS = ['African/African American', 'Admixed American', 'Ashkenazi Jewish', 'East Asian', 'European (Finnish)', 'Middle Eastern', 'European (non-Finnish)', 'Amish', 'South Asian', 'Remaining']

def _float_or_none(value: str | None) -> float | None:
    if value in (None, ''):
        return None
    try:
        return float(value)
    except ValueError:
        return None

def _int_or_none(value: str | None) -> int | None:
    if value in (None, ''):
        return None
    try:
        return int(value)
    except ValueError:
        return None

def _build_clinvar_evidence(clinvar_row: dict[str, str | None]) -> ClinVarEvidence:
    raw_consequence = (clinvar_row.get('Molecular consequence') or '').strip()
    consequence_parts = [c.strip() for c in raw_consequence.split('|') if c.strip()]
    consequence_flag = ConsequenceFlag.MULTIPLE_TO_INVESTIGATE if len(consequence_parts) > 1 else ConsequenceFlag.SINGLE_CLEAR
    accession = clinvar_row.get('Accession')
    return ClinVarEvidence(germline_classification=clinvar_row.get('Germline classification') or None, review_status=clinvar_row.get('Germline review status') or None, last_evaluated=clinvar_row.get('Germline date last evaluated') or None, molecular_consequence_raw=consequence_parts, consequence_flag=consequence_flag, variant_type=clinvar_row.get('Variant type') or None, source_row_ids=[accession] if accession else [])

def _build_gnomad_evidence(gnomad_row: dict[str, str | None] | None) -> GnomadEvidence:
    if gnomad_row is None:
        return GnomadEvidence(status=GnomadMatchStatus.NOT_MATCHED_IN_CURRENT_DATASET)
    population_frequencies: dict[str, float] = {}
    population_observations: dict[str, PopulationObservation] = {}
    for group in _POPULATION_GROUPS:
        ac = _int_or_none(gnomad_row.get(f'Allele Count {group}'))
        an = _int_or_none(gnomad_row.get(f'Allele Number {group}'))
        frequency = ac / an if ac is not None and an not in (None, 0) else None
        population_observations[group] = PopulationObservation(allele_count=ac, allele_number=an, frequency=frequency)
        if frequency is not None:
            population_frequencies[group] = frequency
    return GnomadEvidence(status=GnomadMatchStatus.MATCHED, af=_float_or_none(gnomad_row.get('Allele Frequency')), ac=_int_or_none(gnomad_row.get('Allele Count')), an=_int_or_none(gnomad_row.get('Allele Number')), hom_count=_int_or_none(gnomad_row.get('Homozygote Count')), population_frequencies=population_frequencies, population_observations=population_observations, cadd=_float_or_none(gnomad_row.get('cadd')), revel=_float_or_none(gnomad_row.get('revel_max')), spliceai=_float_or_none(gnomad_row.get('spliceai_ds_max')), pangolin=_float_or_none(gnomad_row.get('pangolin_largest_ds')), sift=gnomad_row.get('sift_max') or None, polyphen=gnomad_row.get('polyphen_max') or None, phylop=_float_or_none(gnomad_row.get('phylop')), groupmax_faf_population=gnomad_row.get('GroupMax FAF group') or None, groupmax_faf=_float_or_none(gnomad_row.get('GroupMax FAF frequency')), filter_status=gnomad_row.get('Filters - joint') or None, flags=[f.strip() for f in (gnomad_row.get('Flags') or '').split(',') if f.strip()], vep_consequence=gnomad_row.get('VEP Annotation') or None, data_source=gnomad_row.get('Source') or None, filter_status_exomes=gnomad_row.get('Filters - exomes') or None, filter_status_genomes=gnomad_row.get('Filters - genomes') or None)

def build_variant_evidence(clinvar_row: dict[str, str | None], gnomad_row: dict[str, str | None] | None, uniprot_curated: UniprotCuratedVariant | None=None, physicochemistry: PhysicochemicalChange | None=None) -> VariantEvidence:
    """
    VariantEvidence pour UN variant, à partir de ses lignes brutes
    ClinVar/gnomAD déjà localisées, plus l'entrée UniProt déjà construite
    (cf. ingestion/uniprot.py, build_uniprot_curated_variant()) et le
    changement physico-chimique déjà construit (cf.
    build_physicochemical_change()) si disponibles pour ce variant.
    """
    return VariantEvidence(clinvar=_build_clinvar_evidence(clinvar_row), gnomad=_build_gnomad_evidence(gnomad_row), uniprot_curated=uniprot_curated, stability=None, physicochemistry=physicochemistry)

def build_evidence_for_corpus(identities: list[VariantIdentity], clinvar_rows: list[dict[str, str | None]], gnomad_rows: list[dict[str, str | None]], uniprot_by_rsid: dict[str, dict] | None=None) -> dict[str, VariantEvidence]:
    """
    Associe chaque VariantIdentity porteuse d'un clinvar_variation_id à son
    VariantEvidence. Les identités sans clinvar_variation_id sont hors
    périmètre MVP (cf. docstring du module) et simplement ignorées ici --
    pas une erreur, juste un choix de portée assumé.

    uniprot_by_rsid : {rsID: feature_brute UniProt} (cf.
    ingestion/uniprot.py, load_uniprot_variants_by_rsid()) -- optionnel,
    jointure par rsID puisque UniProt n'expose pas le VariationID ClinVar
    directement (cf. docstring du module uniprot.py).

    Physico-chimie construite directement depuis ref_aa/alt_aa déjà connus
    sur chaque identité résolue (aucune source externe supplémentaire
    nécessaire, cf. build_physicochemical_change()) -- convertis de 3
    lettres (ClinVar) à 1 lettre via _three_to_one_letter() déjà utilisé
    pour ResidueContext.

    Retourne {clinvar_variation_id: VariantEvidence}.
    """
    clinvar_by_vid: dict[str, dict[str, str | None]] = {}
    for row in clinvar_rows:
        vid = (row.get('VariationID') or '').strip()
        if vid and vid not in clinvar_by_vid:
            clinvar_by_vid[vid] = row
    gnomad_by_vid: dict[str, dict[str, str | None]] = {}
    for row in gnomad_rows:
        vid = (row.get('ClinVar Variation ID') or '').strip()
        if vid:
            gnomad_by_vid[vid] = row
    uniprot_by_rsid = uniprot_by_rsid or {}
    result: dict[str, VariantEvidence] = {}
    for identity in identities:
        vid = identity.external_ids.clinvar_variation_id
        if not vid:
            continue
        clinvar_row = clinvar_by_vid.get(vid)
        if clinvar_row is None:
            continue
        gnomad_row = gnomad_by_vid.get(vid)
        uniprot_curated = None
        rsid = identity.external_ids.rsid
        if rsid and rsid in uniprot_by_rsid:
            selected_feature = select_uniprot_feature(uniprot_by_rsid[rsid], identity.genomic_key.pos, identity.genomic_key.ref, identity.genomic_key.alt)
            if selected_feature is not None:
                uniprot_curated = build_uniprot_curated_variant(selected_feature)
        physicochemistry = None
        ref_aa_three = next((a.ref_aa for a in identity.protein_consequence_annotations if a.ref_aa), None)
        alt_aa_three = next((a.alt_aa for a in identity.protein_consequence_annotations if a.alt_aa), None)
        if ref_aa_three and alt_aa_three:
            ref_aa_one = _three_to_one_letter(ref_aa_three)
            alt_aa_one = _three_to_one_letter(alt_aa_three)
            if ref_aa_one and alt_aa_one:
                physicochemistry = build_physicochemical_change(ref_aa_one, alt_aa_one)
        result[vid] = build_variant_evidence(clinvar_row, gnomad_row, uniprot_curated, physicochemistry)
    return result
