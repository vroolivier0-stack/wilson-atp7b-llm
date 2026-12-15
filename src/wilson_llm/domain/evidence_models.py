"""Scientific evidence contracts."""

from __future__ import annotations

from datetime import date
from enum import Enum
from typing import Literal, Optional, Union
from pydantic import BaseModel, Field, field_validator, model_validator
from wilson_llm.domain.variant_models import ConsequenceFlag, EvidenceGranularity, GnomadMatchStatus, IndependenceStatus

JSONPrimitive = Union[str, int, float, bool, None]
JSONValue = Union[JSONPrimitive, list[JSONPrimitive], dict[str, JSONPrimitive]]

class Provenance(BaseModel):
    """
    Généralisée pour ne pas casser le contrat quand la branche documentaire
    arrivera : source_locator peut être un chemin de fichier local aussi bien
    qu'un PMID/PMCID/DOI/URL.
    """
    source_name: str = Field(min_length=1)
    source_version: Optional[str] = None
    source_record_id: Optional[str] = None
    source_locator: str = Field(min_length=1)
    retrieved_at: date

class EvidenceItem(BaseModel):
    """
    Unité atomique citable de la BRANCHE STRUCTURÉE — cf. note de portée en
    tête de module pour la branche documentaire.
    """
    evidence_id: str = Field(min_length=1)
    type: str = Field(min_length=1)
    source: str = Field(min_length=1)
    value: JSONValue
    granularity: EvidenceGranularity
    provenance: Provenance
    independence_status: IndependenceStatus = IndependenceStatus.UNVERIFIED
    independence_source: Optional[str] = None
    caveats: list[str] = Field(default_factory=list)

    @model_validator(mode='after')
    def _check_independence_source_consistency(self) -> EvidenceItem:
        if self.independence_status == IndependenceStatus.CROSS_REFERENCED and (not self.independence_source):
            raise ValueError('independence_source doit être renseigné quand independence_status=CROSS_REFERENCED')
        if self.independence_status != IndependenceStatus.CROSS_REFERENCED and self.independence_source:
            raise ValueError('independence_source doit rester vide sauf si independence_status=CROSS_REFERENCED')
        return self

class ClinVarEvidence(BaseModel):
    germline_classification: Optional[str] = None
    review_status: Optional[str] = None
    last_evaluated: Optional[str] = None
    molecular_consequence_raw: list[str] = Field(default_factory=list)
    consequence_flag: ConsequenceFlag = ConsequenceFlag.SINGLE_CLEAR
    variant_type: Optional[str] = None
    source_row_ids: list[str] = Field(default_factory=list)

class PopulationObservation(BaseModel):
    """Observation gnomAD pour UNE population, y compris quand la fréquence est indisponible."""
    allele_count: Optional[int] = Field(default=None, ge=0)
    allele_number: Optional[int] = Field(default=None, ge=0)
    frequency: Optional[float] = Field(default=None, ge=0, le=1)

class GnomadEvidence(BaseModel):
    status: GnomadMatchStatus
    af: Optional[float] = Field(default=None, ge=0, le=1)
    ac: Optional[int] = Field(default=None, ge=0)
    an: Optional[int] = Field(default=None, ge=0)
    hom_count: Optional[int] = Field(default=None, ge=0)
    population_frequencies: dict[str, float] = Field(default_factory=dict)
    population_observations: dict[str, PopulationObservation] = Field(default_factory=dict)
    cadd: Optional[float] = Field(default=None, ge=0)
    revel: Optional[float] = Field(default=None, ge=0, le=1)
    spliceai: Optional[float] = Field(default=None, ge=0, le=1)
    pangolin: Optional[float] = Field(default=None, ge=-1, le=1)
    sift: Optional[str] = None
    polyphen: Optional[str] = None
    phylop: Optional[float] = None
    groupmax_faf_population: Optional[str] = None
    groupmax_faf: Optional[float] = Field(default=None, ge=0, le=1)
    filter_status: Optional[str] = None
    flags: list[str] = Field(default_factory=list)
    vep_consequence: Optional[str] = None
    data_source: Optional[str] = None
    filter_status_exomes: Optional[str] = None
    filter_status_genomes: Optional[str] = None

    @field_validator('population_frequencies')
    @classmethod
    def _check_population_frequencies(cls, v: dict[str, float]) -> dict[str, float]:
        for population, freq in v.items():
            if not 0.0 <= freq <= 1.0:
                raise ValueError(f'population_frequencies[{population}]={freq} hors de [0, 1]')
        return v

    @model_validator(mode='after')
    def _check_not_matched_has_no_metrics(self) -> GnomadEvidence:
        if self.status == GnomadMatchStatus.NOT_MATCHED_IN_CURRENT_DATASET:
            scalar_metrics = [self.af, self.ac, self.an, self.hom_count, self.cadd, self.revel, self.spliceai, self.pangolin, self.sift, self.polyphen]
            if any((v is not None for v in scalar_metrics)) or self.population_frequencies or self.population_observations:
                raise ValueError('Aucune métrique gnomAD ne doit être renseignée quand status=NOT_MATCHED_IN_CURRENT_DATASET')
        return self

class UniprotCuratedVariant(BaseModel):
    wild_type: str = Field(min_length=1)
    mutated_type: str = Field(min_length=1)
    xrefs: dict[str, list[str]] = Field(default_factory=dict)
    pubmed_refs: list[str] = Field(default_factory=list)
    pubmed_refs_experimental: list[str] = Field(default_factory=list)
    independence_status: IndependenceStatus = IndependenceStatus.UNVERIFIED
    independence_source: Optional[str] = None

    @model_validator(mode='after')
    def _check_independence_source_consistency(self) -> UniprotCuratedVariant:
        if self.independence_status == IndependenceStatus.CROSS_REFERENCED and (not self.independence_source):
            raise ValueError('independence_source doit être renseigné quand independence_status=CROSS_REFERENCED')
        if self.independence_status != IndependenceStatus.CROSS_REFERENCED and self.independence_source:
            raise ValueError('independence_source doit rester vide sauf si independence_status=CROSS_REFERENCED')
        return self

class LiteratureAbstract(BaseModel):
    """
    UN article scientifique, récupéré via NCBI E-utilities (efetch,
    db=pubmed). content_type est TOUJOURS "abstract" dans ce système --
    AUCUN texte intégral n'est jamais récupéré, jamais prétendu avoir été
    lu. Le PMID peut avoir été découvert via UniProt (cross-référencé),
    mais l'abstract lui-même est récupéré DIRECTEMENT depuis PubMed --
    source primaire pour le contenu, même si la découverte du PMID ne
    l'était pas (cf. evidence/builder.py pour la distinction appliquée).
    """
    pmid: str = Field(min_length=1)
    title: str = Field(min_length=1)
    abstract_text: Optional[str] = None
    journal: Optional[str] = None
    publication_year: Optional[int] = None
    first_author: Optional[str] = None
    author_count: int = Field(default=0, ge=0)
    content_type: Literal['abstract'] = 'abstract'
    retrieved_at: date

class StabilityEvidence(BaseModel):
    """Verrouillée par défaut : cf. docstring du module."""
    ddg_pred: Optional[float] = None
    c_pred: Optional[float] = None
    tool: Optional[str] = Field(default=None, min_length=1)
    sign_convention: Optional[str] = Field(default=None, min_length=1)
    enabled: bool = False

    @model_validator(mode='after')
    def _check_enabled_requires_tool_and_convention(self) -> StabilityEvidence:
        if self.enabled and (not self.tool or not self.sign_convention):
            raise ValueError('enabled=True exige tool et sign_convention renseignés')
        return self
