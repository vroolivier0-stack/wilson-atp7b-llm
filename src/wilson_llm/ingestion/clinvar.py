"""Ingestion du corpus ClinVar ATP7B : parcours, statistiques et candidats."""
from __future__ import annotations
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from wilson_llm.config import ReferenceConfig
from wilson_llm.normalization.variants import RawVariantCandidate
from wilson_llm.ingestion.clinvar_parsing import (ClinVarParsingError, _row_to_candidate, read_clinvar_rows)

@dataclass
class ClinVarIngestionStats:
    """Compteurs d'audit — rendent visibles les lignes exclues, jamais un simple silence."""
    files_read: int = 0
    total_rows: int = 0
    accepted: int = 0
    skipped_non_snv: int = 0
    skipped_unparsable_name: int = 0
    skipped_invalid_coordinates: int = 0
    skipped_invalid_spdi: int = 0
    skipped_files: list[str] = field(default_factory=list)
    # (source_record_id, transcript observé) pour tout transcript divergent
    # de reference.clinvar_transcript -- visibilité, pas rejet automatique.
    transcript_mismatches: list[tuple[str, str]] = field(default_factory=list)

def iter_clinvar_files(root: Path) -> Iterator[Path]:
    """
    Parcourt récursivement le corpus curé (organisé en sous-dossiers par
    domaine structural, cf. captures d'écran de session) à la recherche des
    fichiers clinvar_result*.txt.
    """
    yield from sorted(root.glob("**/clinvar_result*.txt"))

def parse_clinvar_corpus(
    root: Path, reference: ReferenceConfig, stats: ClinVarIngestionStats | None = None
) -> list[RawVariantCandidate]:
    """
    Parse tous les fichiers clinvar_result*.txt sous `root` en
    RawVariantCandidate, selon l'assembly canonique de `reference`.

    Fail-fast immédiat si reference.genomic_assembly != "GRCh38" : cette V1
    ne lit que GRCh38Chromosome/GRCh38Location, pas de liftover.
    """
    if reference.genomic_assembly != "GRCh38":
        raise ClinVarParsingError(
            f"reference.genomic_assembly={reference.genomic_assembly!r} non supporté par "
            "cet ingestor V1 -- seul 'GRCh38' est géré (colonnes GRCh38Chromosome/"
            "GRCh38Location). Aucun liftover n'est effectué."
        )

    stats = stats if stats is not None else ClinVarIngestionStats()
    candidates: list[RawVariantCandidate] = []

    for path in iter_clinvar_files(root):
        stats.files_read += 1
        try:
            rows = read_clinvar_rows(path)
        except ClinVarParsingError:
            stats.skipped_files.append(str(path))
            raise

        for i, row in enumerate(rows):
            stats.total_rows += 1
            source_record_id = (row.get("Accession") or f"{path.name}#{i}")
            result = _row_to_candidate(row, source_record_id, reference)

            if result.transcript_mismatch:
                stats.transcript_mismatches.append((source_record_id, result.transcript_mismatch))

            if result.candidate is None:
                match result.skip_reason:
                    case "non_snv":
                        stats.skipped_non_snv += 1
                    case "unparsable_name":
                        stats.skipped_unparsable_name += 1
                    case "invalid_coordinates":
                        stats.skipped_invalid_coordinates += 1
                    case "invalid_spdi":
                        stats.skipped_invalid_spdi += 1
                continue

            candidates.append(result.candidate)
            stats.accepted += 1

    return candidates


__all__ = ["ClinVarIngestionStats", "ClinVarParsingError", "iter_clinvar_files", "parse_clinvar_corpus", "read_clinvar_rows"]
