"""Variant identity and controlled vocabularies."""

from __future__ import annotations

from datetime import date
from enum import Enum
from typing import Literal, Optional, Union
from pydantic import BaseModel, Field, field_validator, model_validator

class ResolutionStatus(str, Enum):
    """Niveau de confiance de la résolution d'un VariantIdentity."""
    EXACT_ID_MATCH = 'exact_id_match'
    GENOMIC_MATCH = 'genomic_match'
    RSID_ONLY = 'rsid_only'
    PROTEIN_ONLY_UNVERIFIED = 'protein_only_unverified'
    UNMATCHED = 'unmatched'

class ConsistencyStatus(str, Enum):
    """Les annotations HGVSp indépendamment rapportées par les sources concordent-elles ?"""
    CONSISTENT = 'consistent'
    CONFLICTING = 'conflicting'
    UNVERIFIED = 'unverified'

class GnomadMatchStatus(str, Enum):
    MATCHED = 'matched'
    NOT_MATCHED_IN_CURRENT_DATASET = 'not_matched_in_current_dataset'

class ConsequenceFlag(str, Enum):
    """Rapporte la conséquence moléculaire ClinVar TELLE QUE FOURNIE, sans interprétation."""
    SINGLE_CLEAR = 'single_clear'
    MULTIPLE_TO_INVESTIGATE = 'multiple_to_investigate'

class IndependenceStatus(str, Enum):
    """Une source est-elle une preuve primaire ou reflète-t-elle une autre source ?"""
    PRIMARY = 'primary'
    CROSS_REFERENCED = 'cross_referenced'
    UNVERIFIED = 'unverified'

class EvidenceGranularity(str, Enum):
    VARIANT = 'variant'
    RESIDUE = 'residue'
    REGION = 'region'
    PROTEIN = 'protein'

class GenomicKey(BaseModel):
    """Seule identité canonique d'un variant. Jamais dérivée de la conséquence protéique."""
    assembly: str = Field(min_length=1)
    chrom: str = Field(min_length=1)
    pos: int = Field(gt=0)
    ref: str = Field(min_length=1)
    alt: str = Field(min_length=1)
    canonical_spdi: Optional[str] = None

class ExternalIds(BaseModel):
    clinvar_variation_id: Optional[str] = None
    clinvar_allele_id: Optional[str] = None
    rsid: Optional[str] = None

class TranscriptAnnotation(BaseModel):
    """Une annotation transcript DÉRIVÉE, pas l'identité du variant."""
    transcript_id: str = Field(min_length=1)
    version: Optional[str] = None
    hgvs_c: Optional[str] = None
    source: str = Field(min_length=1)
    computed_by: Optional[str] = None

class ProteinConsequenceAnnotation(BaseModel):
    """
    Une annotation protéique DÉRIVÉE, PAS l'identité canonique du variant.

    Ne suppose pas une substitution missense : ref_aa/alt_aa sont optionnels
    pour pouvoir représenter aussi stop-gain, frameshift, délétions, variants
    d'épissage, etc. hgvs_p reste la représentation primaire — elle seule est
    garantie de rester valide quel que soit le type de conséquence.
    """
    uniprot_accession: str = Field(min_length=1)
    hgvs_p: Optional[str] = None
    position: Optional[int] = Field(default=None, ge=1, le=1465)
    ref_aa: Optional[str] = Field(default=None, min_length=1)
    alt_aa: Optional[str] = Field(default=None, min_length=1)
    source: str = Field(min_length=1)
    computed_by: Optional[str] = None

class VariantIdentity(BaseModel):
    """Racine d'agrégation : un objet par variant réel."""
    genomic_key: GenomicKey
    external_ids: ExternalIds = Field(default_factory=ExternalIds)
    transcript_annotations: list[TranscriptAnnotation] = Field(default_factory=list)
    protein_consequence_annotations: list[ProteinConsequenceAnnotation] = Field(default_factory=list)
    resolution_status: ResolutionStatus
    cross_annotation_consistency: ConsistencyStatus = ConsistencyStatus.UNVERIFIED
