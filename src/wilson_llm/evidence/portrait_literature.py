"""Translate literature evidence."""

from __future__ import annotations

from wilson_llm.domain import EvidenceItem, InfoPanel, PortraitSection, SourceReference, UniprotCuratedVariant
from wilson_llm.evidence.portrait_observations import _provenance_url

def build_literature_section(uc: UniprotCuratedVariant | None, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    if uc is None or not uc.pubmed_refs:
        return None
    experimental_count = len(uc.pubmed_refs_experimental)
    total_count = len(uc.pubmed_refs)
    if experimental_count > 0:
        statement = "Des publications associées à ce variant comportent des annotations reliées à des données expérimentales. Cela ne garantit pas que chacune caractérise spécifiquement cette substitution exacte -- certaines peuvent porter sur l'association générale du gène à la maladie."
    else:
        statement = "Des publications sont associées à ce variant, mais aucune de leurs annotations n'est marquée comme provenant d'une preuve expérimentale directe -- il peut s'agir d'informations importées d'autres bases plutôt que de résultats de laboratoire."
    info = InfoPanel(title="D'où viennent ces références ?", body=f"Ces identifiants proviennent des annotations UniProt pour ce variant. UniProt agrège des références ClinVar/ClinGen/dbSNP -- ce n'est pas une source indépendante de la classification clinique déjà rapportée.\n\n{experimental_count} référence(s) sur {total_count} porte(nt) un code de preuve expérimentale (ECO:0000269) plutôt qu'une simple information importée (ECO:0000313). Le contenu des articles n'est ni récupéré ni lu par cette section -- seul le contenu d'un résumé explicitement chargé (fonctionnalité séparée, à la demande) est réellement lu.")
    sources = []
    lit_item = next((i for i in evidence_items if i.type == 'uniprot_literature_seeds'), None)
    if lit_item:
        sources.append(SourceReference(evidence_id=lit_item.evidence_id, label='UniProt', result_summary=f'{total_count} référence(s), dont {experimental_count} expérimentale(s)', external_url=_provenance_url(lit_item)))
    section = PortraitSection(section_id='literature', title='Que montrent les publications ?', biological_statement=statement, info_panels=[info], visual_data={'total_refs': total_count, 'experimental_refs': experimental_count})
    return (section, sources)
