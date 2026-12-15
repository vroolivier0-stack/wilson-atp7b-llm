"""Parsing pur des lignes ClinVar et validation de leur structure."""
from __future__ import annotations
import csv
import re
from pathlib import Path
from typing import NamedTuple
from wilson_llm.config import ReferenceConfig
from wilson_llm.normalization.variants import RawVariantCandidate


# Colonnes INDISPENSABLES à cet ingestor -- sous-ensemble requis, pas une
# égalité stricte avec l'en-tête complet (cf. docstring du module).

_ALLOWED_VARIANT_TYPES = {"single nucleotide variant"}
_SPDI_PATTERN = re.compile(r"^(?P<seq>[^:]+):(?P<pos>\d+):(?P<del>[ACGT]*):(?P<ins>[ACGT]*)$")

REQUIRED_COLUMNS = {
    "Name",
    "Accession",
    "GRCh38Chromosome",
    "GRCh38Location",
    "VariationID",
    "AlleleID(s)",
    "dbSNP ID",
    "Canonical SPDI",
    "Variant type",
}

# En-tête COMPLET vérifié empiriquement sur un enregistrement réel (cf.
# échanges de session) -- conservé pour documentation/traçabilité
# uniquement. La validation programmatique n'utilise que REQUIRED_COLUMNS.
VERIFIED_FULL_HEADER_EXAMPLE = [
    "Name", "Gene(s)", "Protein change", "Condition(s)", "Accession",
    "GRCh37Chromosome", "GRCh37Location", "GRCh38Chromosome", "GRCh38Location",
    "VariationID", "AlleleID(s)", "dbSNP ID", "Canonical SPDI", "Variant type",
    "Molecular consequence", "Germline classification",
    "Germline date last evaluated", "Germline review status",
    "Somatic clinical impact", "Somatic clinical impact date last evaluated",
    "Somatic clinical impact review status", "Oncogenicity classification",
    "Oncogenicity date last evaluated", "Oncogenicity review status",
]

# Exemple réel : "NM_000053.4(ATP7B):c.2131G>T (p.Gly711Trp)"
# Portée limitée au corpus SNV/missense V1 -- cf. docstring du module.
_NAME_PATTERN = re.compile(
    r"^(?P<transcript_id>NM_\d+)\.(?P<transcript_version>\d+)"
    r"\((?P<gene>[^)]+)\):"
    r"(?P<hgvs_c>c\.[^\s(]+)"
    r"(?:\s*\((?P<hgvs_p>p\.[^)]+)\))?"
)

_SIMPLE_HGVSP_PATTERN = re.compile(
    r"^p\.(?P<ref_aa>[A-Za-z]{3})(?P<position>\d+)(?P<alt_aa>[A-Za-z]{3})$"
)
_STOP_GAIN_HGVSP_PATTERN = re.compile(
    r"^p\.(?P<ref_aa>[A-Za-z]{3})(?P<position>\d+)(?:\*|Ter)$"
)


def _parse_hgvs_p(hgvs_p: str | None) -> tuple[str | None, int | None, str | None, str | None]:
    """Retourne (hgvs_p_canonique, position, ref_aa, alt_aa) sans inventer les formes complexes."""
    if not hgvs_p:
        return None, None, None, None
    m = _SIMPLE_HGVSP_PATTERN.match(hgvs_p)
    if m:
        return hgvs_p, int(m.group("position")), m.group("ref_aa"), m.group("alt_aa")
    m = _STOP_GAIN_HGVSP_PATTERN.match(hgvs_p)
    if m:
        # Canonicalisation d'affichage : '*' pour éviter le conflit Ter/* entre sources.
        canonical = f"p.{m.group('ref_aa')}{m.group('position')}*"
        return canonical, int(m.group("position")), m.group("ref_aa"), None
    return hgvs_p, None, None, None

class ClinVarParsingError(RuntimeError):
    """
    Structure de fichier ClinVar inattendue (colonne indispensable
    manquante, assembly non supportée...) — jamais absorbée silencieusement.
    """

class _RowResult(NamedTuple):
    """Résultat pur (sans effet de bord) du traitement d'une ligne -- testable isolément."""
    candidate: RawVariantCandidate | None
    skip_reason: str | None
    transcript_mismatch: str | None

def _parse_name(name: str) -> dict[str, str | None]:
    match = _NAME_PATTERN.match(name)
    return match.groupdict() if match else {}

def _parse_spdi_ref_alt(spdi: str) -> tuple[str | None, str | None]:
    """
    Extrait ref/alt depuis Canonical SPDI (brin +, cohérent gnomAD/VCF).
    JAMAIS depuis le HGVSc de Name (brin codant, potentiellement inversé --
    cf. docstring du module, ATP7B est sur le brin moins).
    """
    match = _SPDI_PATTERN.match(spdi)
    if not match:
        return None, None
    ref, alt = match.group("del"), match.group("ins")
    return (ref or None), (alt or None)

def _read_header(reader: csv.DictReader) -> list[str]:
    header = reader.fieldnames or []
    # Filtre la colonne finale vide (trailing tab observé sur un
    # enregistrement réel) -- pas une divergence réelle.
    return [h for h in header if h]

def _check_required_columns(header: list[str], path: Path) -> None:
    missing = REQUIRED_COLUMNS - set(header)
    if missing:
        raise ClinVarParsingError(
            f"{path} : colonne(s) indispensable(s) manquante(s) : {sorted(missing)}.\n"
            f"Colonnes présentes : {header}"
        )

def read_clinvar_rows(path: Path) -> list[dict[str, str | None]]:
    """
    Lecture brute, SANS transformation : une ligne = un dict de colonnes
    telles que ClinVar les fournit. Conserve tout (classification, condition,
    Protein change brut, colonnes futures inconnues...) pour un usage futur
    par evidence/, au-delà de ce qui alimente RawVariantCandidate ici.
    """
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        header = _read_header(reader)
        _check_required_columns(header, path)
        return list(reader)

def _row_to_candidate(
    row: dict[str, str | None], source_record_id: str, reference: ReferenceConfig
) -> _RowResult:
    """
    Fonction pure : ne modifie aucun état partagé, retourne un résultat que
    l'appelant agrège dans ClinVarIngestionStats.
    """
    variant_type = (row.get("Variant type") or "").strip()
    if variant_type not in _ALLOWED_VARIANT_TYPES:
        return _RowResult(None, "non_snv", None)

    name = (row.get("Name") or "").strip()
    parsed_name = _parse_name(name)
    if not parsed_name:
        return _RowResult(None, "unparsable_name", None)

    transcript_mismatch = None
    transcript_id = parsed_name.get("transcript_id")
    transcript_version = parsed_name.get("transcript_version")
    if transcript_id and transcript_version:
        observed_transcript = f"{transcript_id}.{transcript_version}"
        if observed_transcript != reference.clinvar_transcript:
            transcript_mismatch = observed_transcript

    chrom = (row.get("GRCh38Chromosome") or "").strip() or None
    pos_raw = (row.get("GRCh38Location") or "").strip()
    pos = int(pos_raw) if pos_raw.isdigit() else None
    if not chrom or pos is None:
        return _RowResult(None, "invalid_coordinates", transcript_mismatch)

    spdi = (row.get("Canonical SPDI") or "").strip() or None
    ref, alt = _parse_spdi_ref_alt(spdi) if spdi else (None, None)
    if not ref or not alt:
        return _RowResult(None, "invalid_spdi", transcript_mismatch)

    hgvs_p, protein_position, ref_aa, alt_aa = _parse_hgvs_p(parsed_name.get("hgvs_p"))

    candidate = RawVariantCandidate(
        source="clinvar",
        source_record_id=source_record_id,

        clinvar_variation_id=(row.get("VariationID") or "").strip() or None,
        clinvar_allele_id=(row.get("AlleleID(s)") or "").strip() or None,
        rsid=(row.get("dbSNP ID") or "").strip() or None,

        assembly=reference.genomic_assembly,
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        canonical_spdi=spdi,

        transcript_id=transcript_id,
        transcript_version=transcript_version,
        hgvs_c=parsed_name.get("hgvs_c"),

        hgvs_p=hgvs_p,
        protein_position=protein_position,
        ref_aa=ref_aa,
        alt_aa=alt_aa,
    )
    return _RowResult(candidate, None, transcript_mismatch)

