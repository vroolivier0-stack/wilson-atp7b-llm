"""
tests/unit/test_clinvar_ingestion.py

Tests d'ingestion ClinVar (wilson_llm.ingestion.clinvar) sur des TSV
miniatures construits via tmp_path. Aucun accès aux 76 fichiers réels ici,
volontairement — tests unitaires isolés avant le premier test d'intégration
sur le corpus réel.

La ligne de base (BASE_VALUES) reprend EXACTEMENT l'enregistrement réel
vérifié en session (VCV000555609, brin moins confirmé). Les variantes créées
pour chaque scénario ne modifient que le(s) champ(s) pertinent(s) au test.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from wilson_llm.config import ReferenceConfig
from wilson_llm.ingestion.clinvar import (
    ClinVarIngestionStats,
    ClinVarParsingError,
    iter_clinvar_files,
    parse_clinvar_corpus,
    read_clinvar_rows,
)

COLUMNS = [
    "Name", "Gene(s)", "Protein change", "Condition(s)", "Accession",
    "GRCh37Chromosome", "GRCh37Location", "GRCh38Chromosome", "GRCh38Location",
    "VariationID", "AlleleID(s)", "dbSNP ID", "Canonical SPDI", "Variant type",
    "Molecular consequence", "Germline classification",
    "Germline date last evaluated", "Germline review status",
    "Somatic clinical impact", "Somatic clinical impact date last evaluated",
    "Somatic clinical impact review status", "Oncogenicity classification",
    "Oncogenicity date last evaluated", "Oncogenicity review status",
]

# Enregistrement réel vérifié en session (VCV000555609) -- brin moins confirmé
# (c.2131G>T <-> NC_000013.11:51958534:C:A).
BASE_VALUES = {
    "Name": "NM_000053.4(ATP7B):c.2131G>T (p.Gly711Trp)",
    "Gene(s)": "ATP7B",
    "Protein change": "G711W, G600W, G627W",
    "Condition(s)": "Wilson disease|not provided",
    "Accession": "VCV000555609",
    "GRCh37Chromosome": "13",
    "GRCh37Location": "52532671",
    "GRCh38Chromosome": "13",
    "GRCh38Location": "51958535",
    "VariationID": "555609",
    "AlleleID(s)": "547697",
    "dbSNP ID": "rs1394999756",
    "Canonical SPDI": "NC_000013.11:51958534:C:A",
    "Variant type": "single nucleotide variant",
    "Molecular consequence": "missense variant|intron variant",
    "Germline classification": "Pathogenic/Likely pathogenic",
    "Germline date last evaluated": "Nov 25, 2024",
    "Germline review status": "criteria provided, multiple submitters, no conflicts",
    "Somatic clinical impact": "",
    "Somatic clinical impact date last evaluated": "",
    "Somatic clinical impact review status": "",
    "Oncogenicity classification": "",
    "Oncogenicity date last evaluated": "",
    "Oncogenicity review status": "",
}


def _header_line(columns: list[str] = COLUMNS) -> str:
    return "\t".join(columns) + "\t"  # trailing tab, cf. en-tête réel vérifié


def _row_line(overrides: dict[str, str] | None = None, columns: list[str] = COLUMNS) -> str:
    values = dict(BASE_VALUES)
    if overrides:
        values.update(overrides)
    return "\t".join(values.get(c, "") for c in columns)


def _write_corpus(root: Path, header: str, rows: list[str], filename: str = "clinvar_result.txt") -> Path:
    (root / filename).write_text(header + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return root


@pytest.fixture
def reference() -> ReferenceConfig:
    return ReferenceConfig(
        uniprot_accession="P35670",
        canonical_protein_length=1465,
        clinvar_transcript="NM_000053.4",
        gnomad_transcript="ENST00000242839.10",
        genomic_assembly="GRCh38",
    )


# ============================================================================
# 1. Ligne SNV valide + parsing correct de Name
# ============================================================================

def test_valid_snv_is_accepted_and_name_parsed_correctly(tmp_path, reference):
    _write_corpus(tmp_path, _header_line(), [_row_line()])
    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)

    assert stats.files_read == 1
    assert stats.total_rows == 1
    assert stats.accepted == 1
    assert stats.skipped_non_snv == 0
    assert stats.skipped_unparsable_name == 0
    assert stats.skipped_invalid_coordinates == 0
    assert stats.skipped_invalid_spdi == 0
    assert not stats.transcript_mismatches

    assert len(candidates) == 1
    c = candidates[0]
    assert c.source == "clinvar"
    assert c.source_record_id == "VCV000555609"
    assert c.clinvar_variation_id == "555609"
    assert c.clinvar_allele_id == "547697"
    assert c.rsid == "rs1394999756"
    assert c.assembly == "GRCh38"
    assert c.chrom == "13"
    assert c.pos == 51958535
    assert c.ref == "C"
    assert c.alt == "A"
    assert c.canonical_spdi == "NC_000013.11:51958534:C:A"
    assert c.transcript_id == "NM_000053"
    assert c.transcript_version == "4"
    assert c.hgvs_c == "c.2131G>T"
    assert c.hgvs_p == "p.Gly711Trp"
    assert c.protein_position == 711
    assert c.ref_aa == "Gly"
    assert c.alt_aa == "Trp"


def test_name_parsing_handles_different_values(tmp_path, reference):
    """Variante synthétique du même motif vérifié (mêmes conventions, valeurs différentes)."""
    row = _row_line({
        "Name": "NM_000053.4(ATP7B):c.500A>G (p.Lys167Arg)",
        # Brin moins (cf. motif confirmé) : A/G codant <-> T/C génomique.
        "Canonical SPDI": "NC_000013.11:51999999:T:C",
        "GRCh38Location": "52000000",
    })
    _write_corpus(tmp_path, _header_line(), [row])
    candidates = parse_clinvar_corpus(tmp_path, reference)

    assert len(candidates) == 1
    c = candidates[0]
    assert c.hgvs_c == "c.500A>G"
    assert c.hgvs_p == "p.Lys167Arg"
    assert c.protein_position == 167
    assert c.ref_aa == "Lys"
    assert c.alt_aa == "Arg"
    assert c.ref == "T" and c.alt == "C"


# ============================================================================
# 2. SPDI malformé / absent
# ============================================================================

def test_malformed_spdi_is_rejected(tmp_path, reference):
    row = _row_line({"Canonical SPDI": "not-a-valid-spdi"})
    _write_corpus(tmp_path, _header_line(), [row])
    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert candidates == []
    assert stats.skipped_invalid_spdi == 1
    assert stats.accepted == 0


def test_empty_spdi_is_rejected(tmp_path, reference):
    row = _row_line({"Canonical SPDI": ""})
    _write_corpus(tmp_path, _header_line(), [row])
    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert candidates == []
    assert stats.skipped_invalid_spdi == 1


# ============================================================================
# 3. Coordonnées manquantes
# ============================================================================

def test_missing_grch38_location_is_rejected(tmp_path, reference):
    row = _row_line({"GRCh38Location": ""})
    _write_corpus(tmp_path, _header_line(), [row])
    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert candidates == []
    assert stats.skipped_invalid_coordinates == 1


def test_missing_grch38_chromosome_is_rejected(tmp_path, reference):
    row = _row_line({"GRCh38Chromosome": ""})
    _write_corpus(tmp_path, _header_line(), [row])
    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert candidates == []
    assert stats.skipped_invalid_coordinates == 1


# ============================================================================
# 4. Mauvais transcript -- visible, jamais rejeté automatiquement
# ============================================================================

def test_transcript_mismatch_is_logged_not_rejected(tmp_path, reference):
    row = _row_line({"Name": "NM_000053.3(ATP7B):c.2131G>T (p.Gly711Trp)"})  # version différente
    _write_corpus(tmp_path, _header_line(), [row])
    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)

    assert len(candidates) == 1, "Une divergence de transcript ne doit PAS rejeter la ligne"
    assert stats.accepted == 1
    assert stats.transcript_mismatches == [("VCV000555609", "NM_000053.3")]


# ============================================================================
# 5. Non-SNV
# ============================================================================

def test_non_snv_is_rejected(tmp_path, reference):
    row = _row_line({"Variant type": "deletion"})
    _write_corpus(tmp_path, _header_line(), [row])
    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert candidates == []
    assert stats.skipped_non_snv == 1


# ============================================================================
# 6. Colonne obligatoire absente
# ============================================================================

def test_missing_required_column_raises(tmp_path, reference):
    columns_without_spdi = [c for c in COLUMNS if c != "Canonical SPDI"]
    row = _row_line(columns=columns_without_spdi)
    _write_corpus(tmp_path, _header_line(columns_without_spdi), [row])
    with pytest.raises(ClinVarParsingError, match="Canonical SPDI"):
        parse_clinvar_corpus(tmp_path, reference)


# ============================================================================
# 7. Colonne supplémentaire tolérée
# ============================================================================

def test_extra_column_is_tolerated(tmp_path, reference):
    extra_columns = COLUMNS + ["Some Future ClinVar Column"]
    values = dict(BASE_VALUES)
    values["Some Future ClinVar Column"] = "unexpected but harmless"
    row = "\t".join(values.get(c, "") for c in extra_columns)
    header = "\t".join(extra_columns)
    _write_corpus(tmp_path, header, [row])

    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert len(candidates) == 1
    assert stats.accepted == 1


# ============================================================================
# BONUS -- au-delà des 8 scénarios demandés, couvre d'autres comportements
# déjà établis (contract ReferenceConfig, structure réelle du corpus)
# ============================================================================

def test_read_clinvar_rows_preserves_all_raw_fields(tmp_path):
    _write_corpus(tmp_path, _header_line(), [_row_line()])
    rows = read_clinvar_rows(tmp_path / "clinvar_result.txt")
    assert len(rows) == 1
    row = rows[0]
    # Champs non repris dans RawVariantCandidate, réservés à un futur evidence/.
    assert row["Protein change"] == "G711W, G600W, G627W"
    assert row["Germline classification"] == "Pathogenic/Likely pathogenic"


def test_iter_clinvar_files_recurses_into_domain_subfolders(tmp_path, reference):
    """Reproduit la structure réelle du corpus (sous-dossiers nommés par domaine structural)."""
    domain_dir = tmp_path / "Domaine 1180-1150 (core structure ATPase)"
    domain_dir.mkdir()
    _write_corpus(domain_dir, _header_line(), [_row_line()], filename="clinvar_result.txt")
    _write_corpus(domain_dir, _header_line(), [_row_line({"Accession": "VCV000999999"})],
                  filename="clinvar_result 2.txt")

    assert len(list(iter_clinvar_files(tmp_path))) == 2

    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert stats.files_read == 2
    assert stats.accepted == 2
    assert len(candidates) == 2


def test_non_grch38_assembly_fails_fast(tmp_path):
    non_grch38_reference = ReferenceConfig(
        uniprot_accession="P35670", canonical_protein_length=1465,
        clinvar_transcript="NM_000053.4", gnomad_transcript="ENST00000242839.10",
        genomic_assembly="GRCh37",
    )
    _write_corpus(tmp_path, _header_line(), [_row_line()])
    with pytest.raises(ClinVarParsingError, match="GRCh38"):
        parse_clinvar_corpus(tmp_path, non_grch38_reference)


def test_ragged_row_with_missing_trailing_columns_is_handled(tmp_path, reference):
    """
    Reproduit le format réel observé en session : les colonnes vides de fin
    de ligne (Somatic/Oncogenicity, ici toutes vides) sont tronquées plutôt
    que représentées par des tabulations vides.
    """
    truncated_columns = COLUMNS[:18]  # s'arrête à "Germline review status"
    row = "\t".join(BASE_VALUES[c] for c in truncated_columns)
    _write_corpus(tmp_path, _header_line(), [row])

    stats = ClinVarIngestionStats()
    candidates = parse_clinvar_corpus(tmp_path, reference, stats)
    assert stats.accepted == 1
    assert len(candidates) == 1


def test_stop_gain_hgvsp_is_preserved_and_position_parsed(tmp_path, reference):
    row = _row_line({
        "Name": "NM_000053.4(ATP7B):c.3359T>A (p.Leu1120*)",
        "Canonical SPDI": "NC_000013.11:51900000:A:T",
        "GRCh38Location": "51900001",
        "Molecular consequence": "stop gained",
    })
    _write_corpus(tmp_path, _header_line(), [row])
    candidates = parse_clinvar_corpus(tmp_path, reference)
    assert len(candidates) == 1
    c = candidates[0]
    assert c.hgvs_p == "p.Leu1120*"
    assert c.protein_position == 1120
    assert c.ref_aa == "Leu"
    assert c.alt_aa is None
