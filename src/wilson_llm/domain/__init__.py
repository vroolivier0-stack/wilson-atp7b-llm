"""
src/wilson_llm/domain/__init__.py

Réexporte tous les contrats des 4 sous-modules du domaine, pour que
`from wilson_llm.domain import X` fonctionne quel que soit le fichier qui
définit réellement X -- pattern déjà utilisé de façon cohérente dans
evidence/item_builder.py, evidence/physicochemistry.py,
evidence/portrait_biochemistry.py, evidence/portrait_builder.py,
evidence/portrait_literature.py, evidence/portrait_observations.py,
evidence/portrait_predictions.py, evidence/portrait_structure.py,
evidence/residue_builder.py, evidence/score_interpretation.py,
evidence/source_builder.py -- il manquait seulement ce fichier pour que
l'import fonctionne (il était vide).

Ce fichier ne doit contenir AUCUNE logique, seulement des réexports --
la logique métier reste dans les 4 sous-modules ci-dessous.
"""

from wilson_llm.domain.variant_models import (
    ResolutionStatus,
    ConsistencyStatus,
    GnomadMatchStatus,
    ConsequenceFlag,
    IndependenceStatus,
    EvidenceGranularity,
    GenomicKey,
    ExternalIds,
    TranscriptAnnotation,
    ProteinConsequenceAnnotation,
    VariantIdentity,
)
from wilson_llm.domain.evidence_models import (
    JSONPrimitive,
    JSONValue,
    Provenance,
    EvidenceItem,
    ClinVarEvidence,
    PopulationObservation,
    GnomadEvidence,
    UniprotCuratedVariant,
    LiteratureAbstract,
    StabilityEvidence,
)
from wilson_llm.domain.molecular_models import (
    AminoAcidProperties,
    PhysicochemicalChange,
    VariantEvidence,
    UniprotFeatureAnnotation,
    ConsurfEvidence,
    AlphafoldStructural,
    ResidueContext,
    VariantRecord,
)
from wilson_llm.domain.portrait_models import (
    SourceReference,
    InfoPanel,
    PredictorDisplay,
    FunctionalAnnotationDisplay,
    PopulationDisplay,
    PortraitSection,
    EssentialRow,
    BiologicalPortrait,
)

__all__ = [
    "ResolutionStatus", "ConsistencyStatus", "GnomadMatchStatus", "ConsequenceFlag",
    "IndependenceStatus", "EvidenceGranularity", "GenomicKey", "ExternalIds",
    "TranscriptAnnotation", "ProteinConsequenceAnnotation", "VariantIdentity",
    "JSONPrimitive", "JSONValue", "Provenance", "EvidenceItem", "ClinVarEvidence",
    "PopulationObservation", "GnomadEvidence", "UniprotCuratedVariant",
    "LiteratureAbstract", "StabilityEvidence",
    "AminoAcidProperties", "PhysicochemicalChange", "VariantEvidence",
    "UniprotFeatureAnnotation", "ConsurfEvidence", "AlphafoldStructural",
    "ResidueContext", "VariantRecord",
    "SourceReference", "InfoPanel", "PredictorDisplay", "FunctionalAnnotationDisplay",
    "PopulationDisplay", "PortraitSection", "EssentialRow", "BiologicalPortrait",
]
