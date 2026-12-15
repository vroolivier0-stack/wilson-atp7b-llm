"""
tests/unit/test_variant_normalization.py

Tests du module le plus critique du projet (normalization/variants.py).
Porte sur les vraies classes Pydantic les 15 cas déjà validés en Python pur
pendant la conception :

    BLOC 1 (6) : cas de base de la résolution
    BLOC 2 (5) : cas adversariaux (matching multi-alias, pont transitif
                 rsID, conflit AlleleID, HGVSp textuel vs triplet,
                 coordonnées contradictoires dans un groupe fort)
    BLOC 3 (5) : politique de cohérence protéique conservatrice

Plus deux tests additionnels (BONUS, hors des 15 convenus mais couvrant des
corrections déjà appliquées) : le repli sur ReferenceConfig.uniprot_accession,
et les contraintes de champ pos>0 / protein_position>=1.

Adaptation nécessaire par rapport aux prototypes Python purs : dans le test
du pont transitif rsID, le candidat "C" reçoit ici des coordonnées
génomiques COMPLÈTES (contrairement au prototype, où elles avaient été
délibérément omises pour isoler le message de garde-fou "allèle" du message
"coordonnées") — parce que VariantIdentity.genomic_key est obligatoire dans
le vrai contrat : un candidat sans coordonnées complètes ne peut pas devenir
sa propre identité valide. Le comportement testé (blocage + log) est
inchangé ; seule la raison exacte loggée peut différer.
"""

from __future__ import annotations

import pytest

from wilson_llm.config import ReferenceConfig
from wilson_llm.domain.variant_models import ConsistencyStatus, ResolutionStatus
from wilson_llm.normalization.variants import (
    RawVariantCandidate,
    VariantResolutionError,
    VariantResolver,
)


@pytest.fixture
def reference() -> ReferenceConfig:
    """ReferenceConfig de test — indépendante du vrai pipeline.yaml, aucune dépendance fichier."""
    return ReferenceConfig(
        uniprot_accession="P35670",
        canonical_protein_length=1465,
        clinvar_transcript="NM_000053.4",
        gnomad_transcript="ENST00000242839.10",
        genomic_assembly="GRCh38",
    )


def _resolve(reference: ReferenceConfig, *candidates: RawVariantCandidate):
    resolver = VariantResolver(reference=reference)
    for c in candidates:
        resolver.add_candidate(c)
    return resolver.resolve_all()


def _by_pos(identities, pos: int, alt: str | None = None):
    matches = [
        i for i in identities
        if i.genomic_key.pos == pos and (alt is None or i.genomic_key.alt == alt)
    ]
    assert len(matches) == 1, (
        f"Attendu exactement 1 identity à pos={pos}"
        f"{f', alt={alt}' if alt else ''} — trouvé {len(matches)}."
    )
    return matches[0]


# ============================================================================
# BLOC 1 — cas de base (6)
# ============================================================================

def test_exact_id_match(reference):
    """Cas 1 : match direct par clinvar_variation_id (le cas majoritaire, 54/72 dans l'audit)."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_1",
        clinvar_variation_id="553495", rsid="rs778914828",
        assembly="GRCh38", chrom="13", pos=52443506, ref="T", alt="C",
        transcript_id="NM_000053", hgvs_p="p.Asp1279Gly",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_1",
        clinvar_variation_id="553495", rsid="rs778914828",
        assembly="GRCh38", chrom="13", pos=52443506, ref="T", alt="C",
        transcript_id="ENST00000242839", hgvs_p="p.Asp1279Gly",
    )
    result = _resolve(reference, cv, gn)
    assert not result.unresolvable
    identity = _by_pos(result.identities, 52443506)
    assert identity.resolution_status == ResolutionStatus.EXACT_ID_MATCH
    assert len(identity.transcript_annotations) == 2, "les deux sources doivent avoir contribué"


def test_genomic_match_without_shared_variation_id(reference):
    """Cas 2 : gnomAD sans variation_id renseigné, mais coordonnées identiques -> doit quand même fusionner."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_2", clinvar_variation_id="999001",
        assembly="GRCh38", chrom="13", pos=52440000, ref="G", alt="A",
        transcript_id="NM_000053", hgvs_p="p.Arg100Gln",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_2",  # pas de clinvar_variation_id
        assembly="GRCh38", chrom="13", pos=52440000, ref="G", alt="A",
        transcript_id="ENST00000242839", hgvs_p="p.Arg100Gln",
    )
    result = _resolve(reference, cv, gn)
    identity = _by_pos(result.identities, 52440000)
    assert identity.resolution_status == ResolutionStatus.GENOMIC_MATCH
    assert len(identity.transcript_annotations) == 2


def test_singleton_with_variation_id_is_exact_id_match(reference):
    """Cas 3 : ClinVar seul, non retrouvé dans gnomAD (les 18/72 restants) -- garde sa propre base de résolution."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_3",
        clinvar_variation_id="123456", rsid="rs1111",
        assembly="GRCh38", chrom="13", pos=52450000, ref="C", alt="T",
        hgvs_p="p.Gly50Val",
    )
    result = _resolve(reference, cv)
    identity = _by_pos(result.identities, 52450000)
    assert identity.resolution_status == ResolutionStatus.EXACT_ID_MATCH
    assert len(identity.transcript_annotations) == 0  # pas de transcript_id fourni ici


def test_rsid_shared_but_different_alleles_not_merged(reference):
    """Cas 4 (garde-fou critique) : rsID partagé mais alt alléliques différents -> PAS fusionné."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_4", rsid="rs2222",
        assembly="GRCh38", chrom="13", pos=52460000, ref="A", alt="G",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_4", rsid="rs2222",
        assembly="GRCh38", chrom="13", pos=52460000, ref="A", alt="C",
    )
    result = _resolve(reference, cv, gn)
    identity_g = _by_pos(result.identities, 52460000, alt="G")
    identity_c = _by_pos(result.identities, 52460000, alt="C")
    assert identity_g is not identity_c
    # Chacun garde son propre statut GENOMIC_MATCH (plus fort que RSID_ONLY)
    # car chacun porte ses propres coordonnées complètes malgré le rsID ambigu.
    assert identity_g.resolution_status == ResolutionStatus.GENOMIC_MATCH
    assert identity_c.resolution_status == ResolutionStatus.GENOMIC_MATCH


def test_candidate_without_any_identifier_is_unresolvable(reference):
    """Cas 5 : candidat sans aucun identifiant exploitable -> unresolvable, jamais forcé."""
    lit = RawVariantCandidate(source="literature", source_record_id="lit_1")
    result = _resolve(reference, lit)
    assert result.identities == []
    assert len(result.unresolvable) == 1
    assert result.unresolvable[0].source_record_id == "lit_1"


def test_conflicting_hgvsp_detected(reference):
    """Cas 6 : HGVSp contradictoires malgré variant identique (même variation_id) -> CONFLICTING."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_6", clinvar_variation_id="777777",
        assembly="GRCh38", chrom="13", pos=52470000, ref="T", alt="A",
        hgvs_p="p.Val10Glu",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_6", clinvar_variation_id="777777",
        assembly="GRCh38", chrom="13", pos=52470000, ref="T", alt="A",
        hgvs_p="p.Val10Asp",
    )
    result = _resolve(reference, cv, gn)
    identity = _by_pos(result.identities, 52470000)
    assert identity.cross_annotation_consistency == ConsistencyStatus.CONFLICTING


# ============================================================================
# BLOC 2 — cas adversariaux (5)
# ============================================================================

def test_spdi_and_raw_are_aliases_not_exclusive(reference):
    """Défaut #1 corrigé : ClinVar (SPDI+brut) doit matcher gnomAD (brut seul, sans SPDI)."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_spdi",
        canonical_spdi="NC_000013.11:52443505:T:C",
        assembly="GRCh38", chrom="13", pos=52481000, ref="T", alt="C",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_raw_only",  # PAS de canonical_spdi
        assembly="GRCh38", chrom="13", pos=52481000, ref="T", alt="C",
    )
    result = _resolve(reference, cv, gn)
    identity = _by_pos(result.identities, 52481000)
    assert identity.resolution_status == ResolutionStatus.GENOMIC_MATCH
    assert len(result.identities) == 1


def test_transitive_rsid_bridge_is_blocked(reference):
    """
    Défaut #2 corrigé : A--variationID--B (B sans ref/alt), puis B--rsID--C
    où C contredit A sur l'allèle. Le contrôle doit porter sur le GROUPE
    {A,B} entier, pas sur B isolément (sinon un contrôle paire-locale ne
    verrait rien puisque B n'a pas de ref/alt).

    C reçoit ici des coordonnées complètes (adaptation nécessaire pour le
    vrai contrat, cf. docstring du module) : mêmes assembly/chrom/pos que A,
    mais alt différent.
    """
    a = RawVariantCandidate(
        source="clinvar", source_record_id="A", clinvar_variation_id="v100",
        assembly="GRCh38", chrom="13", pos=52482000, ref="C", alt="T",
    )
    b = RawVariantCandidate(
        source="gnomad", source_record_id="B",
        clinvar_variation_id="v100", rsid="rs9999",  # pas de ref/alt !
    )
    c = RawVariantCandidate(
        source="other", source_record_id="C", rsid="rs9999",
        assembly="GRCh38", chrom="13", pos=52482000, ref="C", alt="G",  # alt CONTRADICTOIRE avec A
    )
    result = _resolve(reference, a, b, c)

    identity_ab = _by_pos(result.identities, 52482000, alt="T")
    identity_c = _by_pos(result.identities, 52482000, alt="G")
    assert identity_ab is not identity_c, (
        "PONT TRANSITIF NON BLOQUÉ : C a été fusionné avec {A,B} malgré la contradiction sur A"
    )
    # A et B ont bien fusionné : leurs identifiants respectifs (variation_id
    # côté A, rsid côté B) se retrouvent tous les deux sur l'identité finale.
    assert identity_ab.external_ids.clinvar_variation_id == "v100"
    assert identity_ab.external_ids.rsid == "rs9999"
    assert result.rsid_guard_log, "Le blocage doit être journalisé, pas juste silencieux"


def test_allele_id_conflict_fails_fast(reference):
    """Défaut #4 corrigé : deux clinvar_allele_id distincts dans un même groupe fort -> erreur, pas un choix arbitraire."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_a",
        clinvar_variation_id="v200", clinvar_allele_id="allele_1",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_a",
        clinvar_variation_id="v200", clinvar_allele_id="allele_2",
    )
    with pytest.raises(VariantResolutionError, match="clinvar_allele_id"):
        _resolve(reference, cv, gn)


def test_hgvsp_textual_diff_same_triplet_is_consistent(reference):
    """Défaut secondaire (a) corrigé : HGVSp textuellement différents mais même triplet -> CONSISTENT."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_x", clinvar_variation_id="v300",
        assembly="GRCh38", chrom="13", pos=52500300, ref="A", alt="G",
        hgvs_p="NM_000053.4(ATP7B):c.3836A>G (p.Asp1279Gly)",
        protein_position=1279, ref_aa="Asp", alt_aa="Gly",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_x", clinvar_variation_id="v300",
        assembly="GRCh38", chrom="13", pos=52500300, ref="A", alt="G",  # mêmes coordonnées que cv
        hgvs_p="p.Asp1279Gly",  # texte différent, même variant
        protein_position=1279, ref_aa="Asp", alt_aa="Gly",
    )
    result = _resolve(reference, cv, gn)
    assert len(result.identities) == 1
    assert result.identities[0].cross_annotation_consistency == ConsistencyStatus.CONSISTENT


def test_strong_group_contradictory_coordinates_raises(reference):
    """Robustesse : un groupe FORT (même variation_id) avec coordonnées contradictoires doit lever, pas se taire."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="cv_bad", clinvar_variation_id="v400",
        assembly="GRCh38", chrom="13", pos=52490000, ref="A", alt="T",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="gn_bad", clinvar_variation_id="v400",
        assembly="GRCh38", chrom="13", pos=52499999, ref="A", alt="T",  # pos DIFFERENTE
    )
    with pytest.raises(VariantResolutionError, match="[Cc]oordonnées"):
        _resolve(reference, cv, gn)


# ============================================================================
# BLOC 3 — politique de cohérence protéique (5)
# ============================================================================

def test_consistency_single_triplet_annotation_is_unverified(reference):
    """Bloqueur #1 corrigé : une seule annotation (même complète) ne peut jamais donner CONSISTENT."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="s1", clinvar_variation_id="v501",
        assembly="GRCh38", chrom="13", pos=52500400, ref="C", alt="A",
        protein_position=100, ref_aa="A", alt_aa="V",
    )
    result = _resolve(reference, cv)
    assert result.identities[0].cross_annotation_consistency == ConsistencyStatus.UNVERIFIED


def test_consistency_single_hgvsp_annotation_is_unverified(reference):
    """Bloqueur #1 corrigé, variante hgvs_p seul : même conclusion, UNVERIFIED."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="s2", clinvar_variation_id="v502",
        assembly="GRCh38", chrom="13", pos=52500500, ref="G", alt="T",
        hgvs_p="p.Ala100Val",
    )
    result = _resolve(reference, cv)
    assert result.identities[0].cross_annotation_consistency == ConsistencyStatus.UNVERIFIED


def test_consistency_two_identical_triplets_is_consistent(reference):
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="t1", clinvar_variation_id="v503",
        assembly="GRCh38", chrom="13", pos=52500600, ref="T", alt="G",
        protein_position=200, ref_aa="G", alt_aa="R",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="t2", clinvar_variation_id="v503",
        assembly="GRCh38", chrom="13", pos=52500600, ref="T", alt="G",
        protein_position=200, ref_aa="G", alt_aa="R",
    )
    result = _resolve(reference, cv, gn)
    assert result.identities[0].cross_annotation_consistency == ConsistencyStatus.CONSISTENT


def test_consistency_two_different_triplets_is_conflicting(reference):
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="t3", clinvar_variation_id="v504",
        assembly="GRCh38", chrom="13", pos=52500700, ref="A", alt="C",
        protein_position=200, ref_aa="G", alt_aa="R",
    )
    gn = RawVariantCandidate(
        source="gnomad", source_record_id="t4", clinvar_variation_id="v504",
        assembly="GRCh38", chrom="13", pos=52500700, ref="A", alt="C",
        protein_position=200, ref_aa="G", alt_aa="W",  # alt différent
    )
    result = _resolve(reference, cv, gn)
    assert result.identities[0].cross_annotation_consistency == ConsistencyStatus.CONFLICTING


def test_consistency_mixed_triplet_and_partial_never_falsely_consistent(reference):
    """
    Cas le plus important du bloqueur #1 : un triplet complet ET une autre
    annotation qui n'a QUE hgvs_p (non comparable sans parser le HGVS) ->
    ne doit JAMAIS être ignoré au profit d'une fausse CONSISTENT.
    """
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="m1", clinvar_variation_id="v505",
        assembly="GRCh38", chrom="13", pos=52500800, ref="C", alt="T",
        protein_position=1279, ref_aa="Asp", alt_aa="Gly",
    )
    uniprot = RawVariantCandidate(
        source="uniprot", source_record_id="m2", clinvar_variation_id="v505",
        assembly="GRCh38", chrom="13", pos=52500800, ref="C", alt="T",
        hgvs_p="p.Asp1279Val",  # pas de triplet structuré, potentiellement contradictoire
    )
    result = _resolve(reference, cv, uniprot)
    assert result.identities[0].cross_annotation_consistency == ConsistencyStatus.UNVERIFIED, (
        "Ne doit JAMAIS être CONSISTENT : le hgvs_p UniProt n'est pas vérifiable contre le triplet"
    )


# ============================================================================
# BONUS — hors des 15 cas convenus, couvre d'autres corrections déjà faites
# ============================================================================

def test_uniprot_accession_defaults_to_reference_when_missing(reference):
    """VariantResolver doit utiliser ReferenceConfig.uniprot_accession, pas dépendre de chaque candidat."""
    cv = RawVariantCandidate(
        source="clinvar", source_record_id="ref1", clinvar_variation_id="v600",
        assembly="GRCh38", chrom="13", pos=52500900, ref="A", alt="T",
        protein_position=50, ref_aa="L", alt_aa="P",
        # uniprot_accession volontairement absent
    )
    result = _resolve(reference, cv)
    annotation = result.identities[0].protein_consequence_annotations[0]
    assert annotation.uniprot_accession == "P35670"


def test_raw_candidate_rejects_non_positive_positions():
    from pydantic import ValidationError

    with pytest.raises(ValidationError):
        RawVariantCandidate(source="clinvar", source_record_id="bad_pos", pos=0)
    with pytest.raises(ValidationError):
        RawVariantCandidate(source="clinvar", source_record_id="bad_protein_pos", protein_position=0)
