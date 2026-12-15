"""Affichage et validation des invariants d'audit du corpus ClinVar curé."""
from wilson_llm.ingestion.clinvar import ClinVarIngestionStats

EXPECTED_FOR_CURRENT_CORPUS = {
    "files_read": 76,
    "total_rows": 76,
    "accepted": 76,
    "skipped_non_snv": 0,
    "skipped_unparsable_name": 0,
    "skipped_invalid_coordinates": 0,
    "skipped_invalid_spdi": 0,
    "transcript_mismatches": 0,
    "raw_candidates": 76,
    "final_identities": 72,
    "unresolvable": 0,
    # 6 blocages multi-alléliques réels (même position, même rsID, allèles
    # différents) -- validation directe du garde-fou rsID du resolver, pas
    # un simple compteur accessoire.
    "rsid_guard_blocks": 6,
}

def print_report(
    ingestion_stats: ClinVarIngestionStats,
    raw_candidate_count: int,
    final_identity_count: int,
    unresolvable_count: int,
    rsid_guard_block_count: int,
) -> None:
    print("=" * 60)
    print("RAPPORT D'AUDIT -- pipeline ClinVar réel")
    print("=" * 60)
    rows = [
        ("Files read", ingestion_stats.files_read),
        ("Total rows", ingestion_stats.total_rows),
        ("Accepted candidates", ingestion_stats.accepted),
        ("Skipped non-SNV", ingestion_stats.skipped_non_snv),
        ("Skipped unparsable Name", ingestion_stats.skipped_unparsable_name),
        ("Skipped invalid coordinates", ingestion_stats.skipped_invalid_coordinates),
        ("Skipped invalid SPDI", ingestion_stats.skipped_invalid_spdi),
        ("Transcript mismatches", len(ingestion_stats.transcript_mismatches)),
        ("Raw candidates", raw_candidate_count),
        ("Final VariantIdentity count", final_identity_count),
        ("Unresolvable candidates", unresolvable_count),
        ("rsID guard blocks", rsid_guard_block_count),
    ]
    label_width = max(len(label) for label, _ in rows)
    for label, value in rows:
        print(f"  {label.ljust(label_width)} : {value}")

    if ingestion_stats.transcript_mismatches:
        print()
        print("  Détail des divergences de transcript :")
        for source_record_id, observed in ingestion_stats.transcript_mismatches:
            print(f"    {source_record_id} -> {observed}")
    print()

def print_corpus_validation(
    ingestion_stats: ClinVarIngestionStats,
    raw_candidate_count: int,
    final_identity_count: int,
    unresolvable_count: int,
    rsid_guard_block_count: int,
) -> None:
    """
    Validation OPTIONNELLE contre les invariants connus du corpus curé
    actuel. Signale toute divergence explicitement, sans faire échouer le
    script -- ce n'est pas une règle générale du pipeline.
    """
    observed = {
        "files_read": ingestion_stats.files_read,
        "total_rows": ingestion_stats.total_rows,
        "accepted": ingestion_stats.accepted,
        "skipped_non_snv": ingestion_stats.skipped_non_snv,
        "skipped_unparsable_name": ingestion_stats.skipped_unparsable_name,
        "skipped_invalid_coordinates": ingestion_stats.skipped_invalid_coordinates,
        "skipped_invalid_spdi": ingestion_stats.skipped_invalid_spdi,
        "transcript_mismatches": len(ingestion_stats.transcript_mismatches),
        "raw_candidates": raw_candidate_count,
        "final_identities": final_identity_count,
        "unresolvable": unresolvable_count,
        "rsid_guard_blocks": rsid_guard_block_count,
    }

    print("=" * 60)
    print("VALIDATION OPTIONNELLE -- invariants connus du corpus curé actuel")
    print("(pas une règle générale du pipeline -- ignore cette section si tu")
    print(" utilises un autre corpus ClinVar)")
    print("=" * 60)
    all_match = True
    for key, expected_value in EXPECTED_FOR_CURRENT_CORPUS.items():
        actual_value = observed[key]
        ok = actual_value == expected_value
        all_match &= ok
        mark = "OK        " if ok else "DIVERGENCE"
        print(f"  [{mark}] {key:28s} attendu={expected_value:<4} obtenu={actual_value}")

    print()
    if all_match:
        print("  Tous les invariants connus correspondent.")
    else:
        print("  Au moins une divergence détectée -- à examiner avant de considérer")
        print("  ce jalon comme confirmé (une divergence n'est pas forcément un bug :")
        print("  vérifie d'abord si le corpus source a changé).")
    print()

