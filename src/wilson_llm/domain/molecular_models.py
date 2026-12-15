"""Molecular, structural and residue-level contracts."""

from __future__ import annotations

from datetime import date
from enum import Enum
from typing import Literal, Optional, Union
from pydantic import BaseModel, Field, field_validator, model_validator
from wilson_llm.domain.evidence_models import ClinVarEvidence, EvidenceItem, GnomadEvidence, StabilityEvidence, UniprotCuratedVariant
from wilson_llm.domain.variant_models import VariantIdentity

class AminoAcidProperties(BaseModel):
    """Propriétés physico-chimiques d'UN acide aminé isolé -- pas d'une substitution."""
    code_one_letter: str = Field(min_length=1, max_length=1)
    code_three_letter: str
    molecular_weight_da: float = Field(gt=0)
    volume_a3: float = Field(gt=0)
    hydrophobicity_kd: float
    charge_physiological: float
    polarity: str
    is_aromatic: bool

class PhysicochemicalChange(BaseModel):
    """
    Transformation WT -> mutant pour UNE substitution. Chaque delta est un
    CONSTAT physico-chimique (ce qui change), jamais une conclusion sur
    l'effet fonctionnel -- cf. règle "aucun brodage" du projet : une
    substitution qui change fortement le volume n'implique PAS
    automatiquement une perturbation fonctionnelle.
    """
    wild_type: AminoAcidProperties
    mutant: AminoAcidProperties
    mass_delta_da: float
    volume_delta_a3: float
    hydrophobicity_delta_kd: float
    charge_delta: float
    polarity_changed: bool
    aromaticity_changed: bool
    grantham_distance: float = Field(ge=0, le=215)
    blosum62_score: int

class VariantEvidence(BaseModel):
    clinvar: Optional[ClinVarEvidence] = None
    gnomad: Optional[GnomadEvidence] = None
    uniprot_curated: Optional[UniprotCuratedVariant] = None
    stability: Optional[StabilityEvidence] = None
    physicochemistry: Optional[PhysicochemicalChange] = None

class UniprotFeatureAnnotation(BaseModel):
    """
    UniProt expose bien plus que des domaines (régions, topologie, motifs,
    sites...), et plusieurs features peuvent se chevaucher sur un même
    résidu — d'où la liste dans ResidueContext.
    """
    feature_type: str = Field(min_length=1)
    name: str = Field(min_length=1)
    begin: int = Field(ge=1, le=1465)
    end: int = Field(ge=1, le=1465)
    description: Optional[str] = None

    @model_validator(mode='after')
    def _check_begin_le_end(self) -> UniprotFeatureAnnotation:
        if self.end < self.begin:
            raise ValueError(f'end ({self.end}) doit être >= begin ({self.begin})')
        return self

class ConsurfEvidence(BaseModel):
    score: float
    grade: int = Field(ge=1, le=9)
    confidence_low: Optional[float] = None
    confidence_high: Optional[float] = None
    buried_exposed: Optional[str] = None
    functional_structural: Optional[str] = None
    msa_coverage: Optional[float] = None
    residue_variety: Optional[str] = None

class AlphafoldStructural(BaseModel):
    chain: str = Field(default='A', min_length=1)
    plddt: float = Field(ge=0, le=100)
    local_contact_count: Optional[int] = None

class ResidueContext(BaseModel):
    """
    Jointure par position seule.

    uniprot_accession + position + ref_aa identifient explicitement le résidu
    (ex. "P35670, position 94, ref_aa=E" = glutamate E94) plutôt qu'un simple
    entier ambigu.

    Décision électrostatique PRISE cette session (auparavant délibérément
    différée, cf. historique du projet) : la grille APBS réelle (fichier DX,
    353x289x321 points, unité kT/e documentée dans le fichier lui-même) est
    extractible par coordonnée. Définition retenue : valeur du potentiel au
    Cα de la position -- choix simple et standard en biologie structurale
    (le Cα est le point de référence usuel d'un résidu), documenté comme un
    choix explicite plutôt qu'une moyenne sur les atomes de la chaîne
    latérale (dont la conformation prédite par AlphaFold est moins fiable
    que le squelette) ou sur une sphère (ajouterait un paramètre de rayon
    supplémentaire sans justification plus forte).

    IMPORTANT : cette grille est calculée sur la structure de RÉFÉRENCE
    (modèle AlphaFold, wild-type) uniquement -- une seule structure, jamais
    de calcul mutant. Le champ ci-dessous décrit l'environnement
    électrostatique DE LA POSITION dans la protéine de référence, JAMAIS
    l'effet électrostatique de la substitution WT->mutant (qui nécessiterait
    une structure et un calcul APBS mutants distincts, non disponibles).
    """
    uniprot_accession: str = Field(default='P35670', min_length=1)
    position: int = Field(ge=1, le=1465)
    ref_aa: str = Field(min_length=1)
    uniprot_annotations: list[UniprotFeatureAnnotation] = Field(default_factory=list)
    consurf: Optional[ConsurfEvidence] = None
    alphafold: Optional[AlphafoldStructural] = None
    electrostatic_potential_kt_e: Optional[float] = None

class VariantRecord(BaseModel):
    """Ce qui circule réellement dans le pipeline une fois un variant résolu."""
    identity: VariantIdentity
    evidence: Optional[VariantEvidence] = None
    residue_context: Optional[ResidueContext] = None
    evidence_items: list[EvidenceItem] = Field(default_factory=list)
