"""Biological portrait presentation contracts."""

from __future__ import annotations

from typing import Optional
from pydantic import BaseModel, Field
from wilson_llm.domain.evidence_models import JSONValue

class SourceReference(BaseModel):
    """
    UNE preuve résolue pour affichage humain -- jamais un evidence_id brut
    affiché tel quel à l'utilisateur (la synthèse n'affiche jamais
    d'identifiants techniques). evidence_id est
    conservé en interne (validation de citations LLM, traçabilité niveau 3),
    jamais rendu directement dans l'UI principale.
    """
    evidence_id: str
    label: str
    result_summary: str
    method_note: Optional[str] = None
    external_url: Optional[str] = None

class InfoPanel(BaseModel):
    """
    Contenu d'un bouton ⓘ. En pratique, le corps intègre à la fois
    l'explication de la méthode ET la valeur observée pour ce variant
    (ex. "Pour cette position : 9/9.") -- pas seulement une explication
    fixe indépendante du variant, contrairement à une version antérieure
    de cette docstring. La distinction qui compte reste : `biological_statement`
    (niveau 2, digéré) vs `InfoPanel.body` (niveau expert-adjacent, détail
    de méthode + valeur).
    """
    title: str
    body: str

class PredictorDisplay(BaseModel):
    """
    UN prédicteur (protéique ou épissage), structuré pour un visuel (grille,
    badges) -- corrige un bug bloquant : une liste de ces objets
    était auparavant stockée comme list[dict] brut dans visual_data
    (dict[str, JSONValue]), rejetée par Pydantic car JSONValue est
    volontairement NON récursif (list[JSONPrimitive] n'autorise pas des
    dict comme éléments). direction est la valeur (str) de ScoreDirection
    (cf. evidence/score_interpretation.py) -- stockée en str ici, PAS en
    important l'Enum, pour que le package domain/ reste sans dépendance vers
    evidence/ (cf. docstring du module : aucune logique métier ici).
    """
    key: str
    label: str
    raw: float | str
    interpretation: Optional[str] = None
    direction: str

class FunctionalAnnotationDisplay(BaseModel):
    """
    UNE annotation topologique/domaine UniProt couvrant la position,
    structurée pour le futur schéma protéique -- même correctif que
    PredictorDisplay ci-dessus (remplace une list[dict] brute rejetée par
    Pydantic).
    """
    feature_type: str
    name: str
    begin: int
    end: int

class PopulationDisplay(BaseModel):
    """Ligne d'affichage populationnelle : toutes les populations restent visibles, même sans donnée calculable."""
    key: str
    label: str
    allele_count: Optional[int] = None
    allele_number: Optional[int] = None
    frequency: Optional[float] = None
    per_million: Optional[float] = None

class PortraitSection(BaseModel):
    """
    UNE section du niveau 2 (une question biologique, cf. maquette
    validée : "Que change la mutation ?", "Cette position est-elle
    conservée ?", etc.). `source_indices` pointe dans
    BiologicalPortrait.sources -- jamais une liste dupliquée par section,
    pour que la même source garde toujours le même numéro affiché sur toute
    la page.

    `visual_data` porte les données STRUCTURÉES SIMPLES (primitives ou dict
    plat de primitives -- ex. fréquences par population, grade ConSurf,
    pLDDT) nécessaires à un futur visuel. Les structures plus complexes
    (LISTES d'objets, ex. les 4 prédicteurs ou les annotations couvrantes)
    utilisent les champs typés dédiés ci-dessous (`predictors`,
    `functional_annotations`), PAS visual_data -- cf. bug bloquant
    corrigé : JSONValue est volontairement non récursif et rejette
    list[dict].
    """
    section_id: str
    title: str
    biological_statement: str
    info_panels: list[InfoPanel] = Field(default_factory=list)
    source_indices: list[int] = Field(default_factory=list)
    visual_data: dict[str, JSONValue] = Field(default_factory=dict)
    predictors: Optional[list[PredictorDisplay]] = None
    functional_annotations: Optional[list[FunctionalAnnotationDisplay]] = None
    population_rows: Optional[list[PopulationDisplay]] = None

class EssentialRow(BaseModel):
    """UNE ligne du tableau "L'essentiel" (niveau 1) -- même règle de source_indices que PortraitSection."""
    label: str
    statement: str
    source_indices: list[int] = Field(default_factory=list)

class BiologicalPortrait(BaseModel):
    """
    Portrait biologique complet d'UN variant. `sources` est LA liste globale
    numérotée (index+1 = numéro affiché ¹²³...), partagée entre essentials
    et sections -- jamais recréée par section.
    """
    query: str
    identity_label: str
    essentials: list[EssentialRow]
    sections: list[PortraitSection]
    sources: list[SourceReference]
    missing_dimensions: list[str] = Field(default_factory=list)
