"""
src/wilson_llm/ingestion/gnomad.py

Parsing du fichier gnomAD (CSV, un seul fichier -- contrairement à ClinVar,
pas un corpus multi-fichiers) vers RawVariantCandidate
(wilson_llm.normalization.variants). Aucune logique de jointure ici -- c'est
la responsabilité de normalization/.

Format confirmé sur le fichier réel (gnomAD v4.1.1, ENSG00000123191, 2051
lignes, 72 colonnes) : CSV standard (virgule), un seul en-tête, un seul
transcript (ENST00000242839.10) sur la totalité du fichier, ref/alt déjà
séparés en colonnes distinctes (Reference/Alternate) -- contrairement à
ClinVar, aucun SPDI à parser : gnomAD fournit directement les coordonnées
génomiques brin + (confirmé par recoupement direct avec le SPDI ClinVar sur
le même variant : VariationID 555609 -> ref=C alt=A des deux côtés).

CONFIRMATION CROISÉE DU BRIN MOINS (cf. ingestion/clinvar.py) : sur un
second exemple réel (stop_lost, Transcript Consequence="c.4398A>G"),
Reference/Alternate gnomAD donnent T/C -- complément inverse exact de A/G
codant. Confirme indépendamment, sur une deuxième source, que Reference/
Alternate gnomAD sont bien en orientation génomique brin +, jamais à
dériver du HGVSc.

PÉRIMÈTRE SNV-ONLY (V1, même politique que ClinVar) : SNV déterminé
structurellement (longueur 1 pour ref ET alt, bases ACGT), gnomAD n'ayant
pas de colonne "Variant type" dédiée contrairement à ClinVar. Vérifié sur le
fichier réel : 2014 SNV / 2051 lignes, 37 indels (inframe_deletion/
insertion) explicitement exclus.

PARSING DE LA CONSÉQUENCE PROTÉIQUE : contrairement à ClinVar (HGVSp
enfoui dans le champ Name), gnomAD expose "Protein Consequence" comme
colonne dédiée déjà au format "p.XxxNNNYyy" pour les substitutions simples.
Le regex utilisé reste volontairement limité à ce motif (portée SNV/
missense de la V1, PAS un parseur HGVS général) -- il rejette
intentionnellement les notations complexes (ex. "p.Ter1466TrpextTer1" pour
un stop_lost, "p.Met1?" pour un start_lost) : ces 4 cas SNV réels du fichier
sont donc explicitement comptés comme non-parsables, jamais interprétés à
l'aveugle.

CE QUI N'EST PAS FAIT ICI (délibérément, même politique que ClinVar) :
- Les filtres qualité (Filters - exomes/genomes/joint, colonnes réelles
  confirmées : PASS/NA/AC0) ne sont PAS appliqués au stade de l'ingestion.
  Ils restent disponibles dans les lignes brutes (read_gnomad_rows) pour une
  interprétation ultérieure par evidence/builder.py, qui n'existe pas
  encore -- décider de leur sémantique maintenant serait prématuré.
- Les scores in silico (cadd, revel_max, spliceai_ds_max,
  pangolin_largest_ds, phylop, sift_max, polyphen_max) et les fréquences
  par population NE SONT PAS extraits ici : ce module ne produit que des
  RawVariantCandidate pour la normalisation, pas des GnomadEvidence. Ces
  colonnes restent accessibles dans les lignes brutes pour evidence/.
  Note : `phylop` n'existe actuellement dans AUCUN champ de
  domain/models.py.GnomadEvidence (contrat figé, non modifié ici) -- gap à
  traiter au moment de construire evidence/builder.py, pas avant.

Assembly : gnomAD v4.1.1 est GRCh38 par construction (convention gnomAD
v4.x, pas de colonne d'assembly alternative dans ce fichier -- à la
différence de ClinVar qui expose GRCh37 ET GRCh38). Le même garde-fou
fail-fast que ClinVar est conservé par cohérence architecturale : si
reference.genomic_assembly n'est pas "GRCh38", ce module échoue avant même
de lire le fichier.

Déduplication : non gérée ici, même politique que ClinVar -- le resolver
fusionne déjà naturellement les candidats partageant un identifiant fort.
"""

from __future__ import annotations

import csv
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import NamedTuple

from wilson_llm.config import ReferenceConfig
from wilson_llm.normalization.variants import RawVariantCandidate

# Colonnes INDISPENSABLES à cet ingestor -- sous-ensemble requis, pas une
# égalité stricte avec l'en-tête complet (même politique que ClinVar).
REQUIRED_COLUMNS = {
    "gnomAD ID",
    "Chromosome",
    "Position",
    "rsIDs",
    "Reference",
    "Alternate",
    "Transcript",
    "Protein Consequence",
    "Transcript Consequence",
    "ClinVar Variation ID",
}

# En-tête COMPLET vérifié empiriquement sur le fichier réel (72 colonnes,
# gnomAD v4.1.1 ENSG00000123191) -- conservé pour documentation/traçabilité
# uniquement. La validation programmatique n'utilise que REQUIRED_COLUMNS.
VERIFIED_FULL_HEADER_EXAMPLE = [
    "gnomAD ID", "Chromosome", "Position", "rsIDs", "Reference", "Alternate",
    "Source", "Filters - exomes", "Filters - genomes", "Transcript",
    "HGVS Consequence", "Protein Consequence", "Transcript Consequence",
    "VEP Annotation", "ClinVar Germline Classification", "ClinVar Variation ID",
    "Flags", "Allele Count", "Allele Number", "Allele Frequency",
    "Homozygote Count", "Hemizygote Count", "Filters - joint",
    "GroupMax FAF group", "GroupMax FAF frequency", "cadd", "revel_max",
    "spliceai_ds_max", "pangolin_largest_ds", "phylop", "sift_max", "polyphen_max",
    # + 40 colonnes de fréquences par population (10 groupes x 4 champs),
    # non nécessaires à REQUIRED_COLUMNS, disponibles via read_gnomad_rows.
]

# Exemple réel : "p.Gly711Trp". Portée limitée aux substitutions simples
# (corpus SNV/missense V1) -- PAS un parseur HGVS général : rejette
# intentionnellement "p.Ter1466TrpextTer1", "p.Met1?", etc.
_PROTEIN_CONSEQUENCE_PATTERN = re.compile(
    r"^p\.(?P<ref_aa>[A-Za-z]{3})(?P<position>\d+)(?P<alt_aa>[A-Za-z]{3})$"
)
_STOP_GAIN_PATTERN = re.compile(
    r"^p\.(?P<ref_aa>[A-Za-z]{3})(?P<position>\d+)(?:\*|Ter)$"
)
_PROTEIN_POSITION_PREFIX = re.compile(r"^p\.(?P<ref_aa>[A-Za-z]{3})(?P<position>\d+)")

def _parse_protein_consequence(value: str) -> tuple[str, int | None, str | None, str | None]:
    """Conserve toujours le HGVSp ; structure missense/stop-gain, sinon seulement le préfixe sûr."""
    m = _PROTEIN_CONSEQUENCE_PATTERN.match(value)
    if m:
        return value, int(m.group("position")), m.group("ref_aa"), m.group("alt_aa")
    m = _STOP_GAIN_PATTERN.match(value)
    if m:
        canonical = f"p.{m.group('ref_aa')}{m.group('position')}*"
        return canonical, int(m.group("position")), m.group("ref_aa"), None
    m = _PROTEIN_POSITION_PREFIX.match(value)
    if m:
        return value, int(m.group("position")), m.group("ref_aa"), None
    return value, None, None, None

_ACGT = set("ACGT")


class GnomadParsingError(RuntimeError):
    """
    Structure de fichier gnomAD inattendue (colonne indispensable manquante,
    assembly non supportée...) — jamais absorbée silencieusement.
    """


@dataclass
class GnomadIngestionStats:
    """Compteurs d'audit — rendent visibles les lignes exclues, jamais un simple silence."""
    total_rows: int = 0
    accepted: int = 0
    skipped_non_snv: int = 0
    skipped_invalid_coordinates: int = 0
    skipped_unparsable_protein_consequence: int = 0
    transcript_mismatches: list[tuple[str, str]] = field(default_factory=list)


class _RowResult(NamedTuple):
    """Résultat pur (sans effet de bord) du traitement d'une ligne -- testable isolément."""
    candidate: RawVariantCandidate | None
    skip_reason: str | None
    transcript_mismatch: str | None


def _is_snv(ref: str, alt: str) -> bool:
    """SNV déterminé structurellement (pas de colonne 'Variant type' dans gnomAD, cf. docstring)."""
    return len(ref) == 1 and len(alt) == 1 and ref in _ACGT and alt in _ACGT


def _read_header(reader: csv.DictReader) -> list[str]:
    return reader.fieldnames or []


def _check_required_columns(header: list[str], path: Path) -> None:
    missing = REQUIRED_COLUMNS - set(header)
    if missing:
        raise GnomadParsingError(
            f"{path} : colonne(s) indispensable(s) manquante(s) : {sorted(missing)}.\n"
            f"Colonnes présentes : {header}"
        )


def read_gnomad_rows(path: Path) -> list[dict[str, str | None]]:
    """
    Lecture brute, SANS transformation : une ligne = un dict de colonnes
    telles que gnomAD les fournit. Conserve tout (filtres qualité, scores in
    silico, fréquences par population...) pour un usage futur par evidence/,
    au-delà de ce qui alimente RawVariantCandidate ici.
    """
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        header = _read_header(reader)
        _check_required_columns(header, path)
        return list(reader)


def _row_to_candidate(
    row: dict[str, str | None], source_record_id: str, reference: ReferenceConfig
) -> _RowResult:
    """Fonction pure : ne modifie aucun état partagé, retourne un résultat que l'appelant agrège."""
    ref = (row.get("Reference") or "").strip()
    alt = (row.get("Alternate") or "").strip()
    if not _is_snv(ref, alt):
        return _RowResult(None, "non_snv", None)

    chrom = (row.get("Chromosome") or "").strip() or None
    pos_raw = (row.get("Position") or "").strip()
    pos = int(pos_raw) if pos_raw.isdigit() else None
    if not chrom or pos is None:
        return _RowResult(None, "invalid_coordinates", None)

    transcript_raw = (row.get("Transcript") or "").strip()
    if transcript_raw and "." in transcript_raw:
        transcript_id, _, transcript_version = transcript_raw.rpartition(".")
    else:
        transcript_id, transcript_version = (transcript_raw or None), None

    transcript_mismatch = None
    if transcript_id and transcript_version:
        observed_transcript = f"{transcript_id}.{transcript_version}"
        if observed_transcript != reference.gnomad_transcript:
            transcript_mismatch = observed_transcript

    protein_consequence = (row.get("Protein Consequence") or "").strip()
    if not protein_consequence:
        return _RowResult(None, "unparsable_protein_consequence", transcript_mismatch)

    hgvs_p, protein_position, ref_aa, alt_aa = _parse_protein_consequence(protein_consequence)

    candidate = RawVariantCandidate(
        source="gnomad",
        source_record_id=source_record_id,

        clinvar_variation_id=(row.get("ClinVar Variation ID") or "").strip() or None,
        clinvar_allele_id=None,

        rsid=(row.get("rsIDs") or "").strip() or None,

        assembly=reference.genomic_assembly,
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        canonical_spdi=None,

        transcript_id=transcript_id,
        transcript_version=transcript_version,
        hgvs_c=(row.get("Transcript Consequence") or "").strip() or None,

        hgvs_p=hgvs_p or None,
        protein_position=protein_position,
        ref_aa=ref_aa,
        alt_aa=alt_aa,
    )
    return _RowResult(candidate, None, transcript_mismatch)


def parse_gnomad_file(
    path: Path, reference: ReferenceConfig, stats: GnomadIngestionStats | None = None
) -> list[RawVariantCandidate]:
    """
    Parse le fichier gnomAD unique en RawVariantCandidate.

    Fail-fast immédiat si reference.genomic_assembly != "GRCh38" -- gnomAD
    v4.1.1 est GRCh38 par construction, aucune colonne d'assembly
    alternative dans ce fichier (à la différence de ClinVar).
    """
    if reference.genomic_assembly != "GRCh38":
        raise GnomadParsingError(
            f"reference.genomic_assembly={reference.genomic_assembly!r} non supporté par "
            "cet ingestor V1 -- gnomAD v4.1.1 est GRCh38 par construction."
        )

    stats = stats if stats is not None else GnomadIngestionStats()
    candidates: list[RawVariantCandidate] = []

    rows = read_gnomad_rows(path)

    for row in rows:
        stats.total_rows += 1
        source_record_id = row.get("gnomAD ID") or f"{path.name}#{stats.total_rows}"
        result = _row_to_candidate(row, source_record_id, reference)

        if result.transcript_mismatch:
            stats.transcript_mismatches.append((source_record_id, result.transcript_mismatch))

        if result.candidate is None:
            match result.skip_reason:
                case "non_snv":
                    stats.skipped_non_snv += 1
                case "invalid_coordinates":
                    stats.skipped_invalid_coordinates += 1
                case "unparsable_protein_consequence":
                    stats.skipped_unparsable_protein_consequence += 1
            continue

        candidates.append(result.candidate)
        stats.accepted += 1

    return candidates
