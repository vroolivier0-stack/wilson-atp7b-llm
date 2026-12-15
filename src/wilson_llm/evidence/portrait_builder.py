"""Assemble the complete BiologicalPortrait."""

from __future__ import annotations

from wilson_llm.domain import BiologicalPortrait, EssentialRow, EvidenceItem, LiteratureAbstract, PhysicochemicalChange, ResidueContext, UniprotCuratedVariant, UniprotFeatureAnnotation, VariantEvidence, VariantIdentity
from wilson_llm.evidence.portrait_observations import build_clinical_section, build_population_section
from wilson_llm.evidence.portrait_literature import build_literature_section
from wilson_llm.evidence.portrait_biochemistry import build_conservation_section, build_physicochemistry_section
from wilson_llm.evidence.portrait_structure import build_stop_gain_section, build_localization_section, build_structure_section
from wilson_llm.evidence.portrait_predictions import build_protein_prediction_section, build_splicing_section

def build_biological_portrait(query: str, identity_label: str, evidence: VariantEvidence | None, residue_context: ResidueContext | None, position: int | None, insilico_scores: dict, evidence_items: list[EvidenceItem], functional_annotations: list[UniprotFeatureAnnotation]) -> BiologicalPortrait:
    all_sources: list[SourceReference] = []

    def _register(new_sources: list[SourceReference]) -> list[int]:
        indices = []
        for src in new_sources:
            existing = next((i for i, s in enumerate(all_sources) if s.evidence_id == src.evidence_id), None)
            if existing is None:
                all_sources.append(src)
                indices.append(len(all_sources) - 1)
            else:
                indices.append(existing)
        return indices
    sections: list[PortraitSection] = []
    essentials: list[EssentialRow] = []
    missing_dimensions: list[str] = []
    clinvar = evidence.clinvar if evidence else None
    gnomad = evidence.gnomad if evidence else None
    consurf = residue_context.consurf if residue_context else None
    alphafold = residue_context.alphafold if residue_context else None
    electrostatic = residue_context.electrostatic_potential_kt_e if residue_context else None
    uc = evidence.uniprot_curated if evidence else None
    pc = evidence.physicochemistry if evidence else None
    result = build_clinical_section(clinvar, gnomad, evidence_items)
    if result:
        section, classification_fr, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
        essentials.append(EssentialRow(label='Classification clinique', statement=classification_fr, source_indices=indices))
    result = build_population_section(gnomad, evidence_items)
    if result:
        section, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
        essentials.append(EssentialRow(label='Observation dans la population', statement=section.biological_statement, source_indices=indices))
    result = build_conservation_section(gnomad, consurf, evidence_items)
    if result:
        section, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
        essentials.append(EssentialRow(label='Évolution de la position', statement=section.biological_statement, source_indices=indices))
    result = build_physicochemistry_section(pc, evidence_items)
    if result is None:
        result = build_stop_gain_section(identity_label, position, clinvar, evidence_items)
    if result:
        section, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
        essentials.append(EssentialRow(label='Nature du changement moléculaire', statement=section.biological_statement, source_indices=indices))
    if position is not None:
        result = build_localization_section(position, functional_annotations, evidence_items)
        if result:
            section, srcs = result
            indices = _register(srcs)
            section.source_indices = indices
            sections.append(section)
    result = build_structure_section(alphafold, electrostatic, evidence_items)
    if result:
        section, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
    result = build_protein_prediction_section(insilico_scores, evidence_items)
    if result:
        section, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
        essentials.append(EssentialRow(label='Effet sur la protéine', statement=section.biological_statement, source_indices=indices))
    result = build_splicing_section(insilico_scores, evidence_items)
    if result:
        section, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
        essentials.append(EssentialRow(label='Épissage', statement=section.biological_statement, source_indices=indices))
    result = build_literature_section(uc, evidence_items)
    if result:
        section, srcs = result
        indices = _register(srcs)
        section.source_indices = indices
        sections.append(section)
    if evidence is None or evidence.stability is None or (not evidence.stability.enabled):
        missing_dimensions.append('Stabilité protéique -- aucune donnée couvrant cette substitution exacte')
    return BiologicalPortrait(query=query, identity_label=identity_label, essentials=essentials, sections=sections, sources=all_sources, missing_dimensions=missing_dimensions)
