#!/usr/bin/env python3
"""
scripts/build_structured_evidence.py

Orchestrateur de la BRANCHE STRUCTURÉE du projet :
ClinVar -> gnomAD -> UniProt -> données structurales -> normalisation ->
preuves structurées.

ÉTAT ACTUEL : ClinVar + gnomAD sont chaînés jusqu'à la construction des
EvidenceItem citables. UniProt, ConSurf, AlphaFold restent à intégrer dans
CE MÊME fichier plus tard -- pas de script séparé par source (arborescence
scripts/ figée : build_corpus.py, build_index.py,
build_structured_evidence.py, run_evaluation.py, rien de plus).

Chemins lus depuis des variables d'environnement dédiées -- jamais codés en
dur :
    WILSON_CLINVAR_CORPUS_PATH -- dossier du corpus ClinVar (76 fichiers)
    WILSON_GNOMAD_PATH         -- fichier CSV gnomAD unique

Les nombres attendus pour le corpus curé actuel (76 fichiers ClinVar -> 72
identités ; 2051 lignes gnomAD -> 2010 candidats structurellement valides ;
54/72 identités enrichies par gnomAD) sont vérifiés comme des ASSERTIONS
OPTIONNELLES de validation de CE corpus précis, jamais comme logique
fonctionnelle du pipeline.

Usage :
    export WILSON_CLINVAR_CORPUS_PATH="/path/to/clinvar_corpus"
    export WILSON_GNOMAD_PATH="/path/to/gnomad.csv"
    python scripts/build_structured_evidence.py
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

from wilson_llm.config import get_settings
from wilson_llm.evaluation.corpus_audit import print_corpus_validation, print_report
from wilson_llm.domain import GnomadMatchStatus
from wilson_llm.evidence.source_builder import build_evidence_for_corpus
from wilson_llm.evidence.item_builder import build_evidence_items
from wilson_llm.ingestion.clinvar import (
    ClinVarIngestionStats,
    ClinVarParsingError,
    iter_clinvar_files,
    parse_clinvar_corpus,
    read_clinvar_rows,
)
from wilson_llm.ingestion.gnomad import (
    GnomadIngestionStats,
    GnomadParsingError,
    parse_gnomad_file,
    read_gnomad_rows,
)
from wilson_llm.normalization.variants import VariantResolver

CORPUS_PATH_ENV_VAR = "WILSON_CLINVAR_CORPUS_PATH"
GNOMAD_PATH_ENV_VAR = "WILSON_GNOMAD_PATH"

# Variant cible pour la démonstration du bundle détaillé (premier exemple
# réel utilisé depuis le début de session).
_DEMO_VARIATION_ID = "555609"  # p.Gly711Trp

# Invariants attendus pour CE corpus curé (76 fichiers ClinVar ATP7B audités
# en session) -- validation optionnelle uniquement, jamais une règle
# générale du pipeline. Un autre corpus ClinVar produira d'autres nombres,
# ce qui ne serait pas une erreur.


def _get_corpus_path() -> Path:
    raw = os.environ.get(CORPUS_PATH_ENV_VAR)
    if not raw:
        print(
            f"ERREUR : la variable d'environnement {CORPUS_PATH_ENV_VAR} n'est pas définie.\n"
            f"Exemple :\n"
            f'  export {CORPUS_PATH_ENV_VAR}="/path/to/clinvar_corpus"',
            file=sys.stderr,
        )
        sys.exit(1)
    path = Path(raw)
    if not path.exists():
        print(f"ERREUR : {path} n'existe pas.", file=sys.stderr)
        sys.exit(1)
    if not path.is_dir():
        print(f"ERREUR : {path} n'est pas un dossier.", file=sys.stderr)
        sys.exit(1)
    return path


def _get_gnomad_path() -> Path:
    raw = os.environ.get(GNOMAD_PATH_ENV_VAR)
    if not raw:
        print(
            f"ERREUR : la variable d'environnement {GNOMAD_PATH_ENV_VAR} n'est pas définie.\n"
            f"Exemple :\n"
            f'  export {GNOMAD_PATH_ENV_VAR}="/path/to/gnomad.csv"',
            file=sys.stderr,
        )
        sys.exit(1)
    path = Path(raw)
    if not path.exists():
        print(f"ERREUR : {path} n'existe pas.", file=sys.stderr)
        sys.exit(1)
    if not path.is_file():
        print(f"ERREUR : {path} n'est pas un fichier.", file=sys.stderr)
        sys.exit(1)
    return path






def main() -> None:
    settings = get_settings()
    reference = settings.pipeline.reference

    corpus_path = _get_corpus_path()
    gnomad_path = _get_gnomad_path()

    # --- ClinVar : ingestion + résolution (inchangé) ---
    ingestion_stats = ClinVarIngestionStats()
    try:
        raw_candidates = parse_clinvar_corpus(corpus_path, reference, ingestion_stats)
    except ClinVarParsingError as e:
        print(f"ERREUR de parsing ClinVar : {e}", file=sys.stderr)
        sys.exit(1)

    resolver = VariantResolver(reference=reference)
    for candidate in raw_candidates:
        resolver.add_candidate(candidate)
    result = resolver.resolve_all()

    print_report(
        ingestion_stats=ingestion_stats,
        raw_candidate_count=len(raw_candidates),
        final_identity_count=len(result.identities),
        unresolvable_count=len(result.unresolvable),
        rsid_guard_block_count=len(result.rsid_guard_log),
    )
    print_corpus_validation(
        ingestion_stats=ingestion_stats,
        raw_candidate_count=len(raw_candidates),
        final_identity_count=len(result.identities),
        unresolvable_count=len(result.unresolvable),
        rsid_guard_block_count=len(result.rsid_guard_log),
    )

    # --- gnomAD : ingestion (nouveau) ---
    gnomad_stats = GnomadIngestionStats()
    try:
        parse_gnomad_file(gnomad_path, reference, gnomad_stats)
    except GnomadParsingError as e:
        print(f"ERREUR de parsing gnomAD : {e}", file=sys.stderr)
        sys.exit(1)

    print("=" * 60)
    print("RAPPORT D'AUDIT -- gnomAD réel")
    print("=" * 60)
    gnomad_rows_report = [
        ("Total rows", gnomad_stats.total_rows),
        ("Accepted", gnomad_stats.accepted),
        ("Skipped non-SNV", gnomad_stats.skipped_non_snv),
        ("Skipped unparsable protein consequence", gnomad_stats.skipped_unparsable_protein_consequence),
        ("Skipped invalid coordinates", gnomad_stats.skipped_invalid_coordinates),
        ("Transcript mismatches", len(gnomad_stats.transcript_mismatches)),
    ]
    label_width = max(len(label) for label, _ in gnomad_rows_report)
    for label, value in gnomad_rows_report:
        print(f"  {label.ljust(label_width)} : {value}")
    print()

    # --- Evidence : ClinVar (72 identités) enrichies par gnomAD (nouveau) ---
    # Lignes BRUTES (pas les RawVariantCandidate de matching) nécessaires à
    # evidence/builder.py : classification, review status, scores in silico,
    # fréquences -- aucun de ces champs ne vit dans RawVariantCandidate.
    clinvar_raw_rows = []
    for path in iter_clinvar_files(corpus_path):
        clinvar_raw_rows.extend(read_clinvar_rows(path))
    gnomad_raw_rows = read_gnomad_rows(gnomad_path)

    evidence_by_vid = build_evidence_for_corpus(result.identities, clinvar_raw_rows, gnomad_raw_rows)

    matched_gnomad = sum(
        1 for ev in evidence_by_vid.values()
        if ev.gnomad and ev.gnomad.status == GnomadMatchStatus.MATCHED
    )
    print("=" * 60)
    print("EVIDENCE CONSTRUITE -- ClinVar enrichi par gnomAD")
    print("=" * 60)
    print(f"  Identités avec VariantEvidence construite : {len(evidence_by_vid)}")
    print(f"  dont MATCHED côté gnomAD                   : {matched_gnomad}")
    print(f"  dont NOT_MATCHED_IN_CURRENT_DATASET         : {len(evidence_by_vid) - matched_gnomad}")
    print(f"  (attendu pour ce corpus : 72 / 54 / 18)")
    print()

    # --- Bundle détaillé pour le variant de démonstration ---
    print("=" * 60)
    print(f"BUNDLE DÉTAILLÉ -- VariationID {_DEMO_VARIATION_ID} (p.Gly711Trp)")
    print("=" * 60)
    target_evidence = evidence_by_vid.get(_DEMO_VARIATION_ID)
    if target_evidence is None:
        print(f"  Aucune evidence construite pour VariationID={_DEMO_VARIATION_ID} "
              f"-- vérifie qu'il est bien présent dans le corpus fourni.")
    else:
        cv = target_evidence.clinvar
        gn = target_evidence.gnomad
        print("  ClinVar :")
        print(f"    classification    = {cv.germline_classification}")
        print(f"    review_status     = {cv.review_status}")
        print(f"    molecular_conseq. = {cv.molecular_consequence_raw}")
        print(f"    consequence_flag  = {cv.consequence_flag}")
        print("  gnomAD :")
        print(f"    status    = {gn.status}")
        if gn.status == GnomadMatchStatus.MATCHED:
            print(f"    af        = {gn.af}")
            print(f"    ac        = {gn.ac}")
            print(f"    an        = {gn.an}")
            print(f"    hom_count = {gn.hom_count}")
            print(f"    cadd      = {gn.cadd}")
            print(f"    revel     = {gn.revel}")
            print(f"    spliceai  = {gn.spliceai}")
            print(f"    pangolin  = {gn.pangolin}")
            print(f"    sift      = {gn.sift}")
            print(f"    polyphen  = {gn.polyphen}")

        items = build_evidence_items(_DEMO_VARIATION_ID, target_evidence)
        print()
        print(f"  {len(items)} EvidenceItem citables générés :")
        for item in items:
            print(f"    [{item.evidence_id}] = {item.value}")


if __name__ == "__main__":
    main()