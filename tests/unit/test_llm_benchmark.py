"""Règles de notation de l'évaluation LLM, testées avec de fausses réponses (sans LLM ni données)."""
from __future__ import annotations

from datetime import date

import pytest

from wilson_llm.domain import EvidenceItem
from wilson_llm.evaluation.llm_benchmark import (
    BenchmarkQuestion,
    ModelResult,
    VariantFacts,
    build_questions,
    classification_matches,
    detect_refusal,
    exact_refusal,
    number_matches,
    render_markdown,
    score_answer,
    select_variants,
    summarize,
)
from wilson_llm.generation.citations import validate_citations

H1069Q = VariantFacts("3848", "p.His1069Gln", "Pathogenic", 1523)


def _facts(n: int) -> list[VariantFacts]:
    return [VariantFacts(str(1000 + i), f"v{i}", "Pathogenic", 10 + i) for i in range(n)]


# --- Construction ---------------------------------------------------------

def test_ten_variants_give_thirty_questions_of_three_kinds():
    questions = build_questions(_facts(10))
    assert len(questions) == 30
    assert {q.kind for q in questions} == {"classification", "nombre_alleles", "hors_preuves"}
    assert all(q.expected is None for q in questions if q.kind == "hors_preuves")


def test_selection_is_deterministic_and_skips_unusable_variants():
    pool = _facts(40) + [
        VariantFacts("9", "incertain", "Uncertain significance", 5),
        VariantFacts("8", "absent", "Pathogenic", 0),
    ]
    first = select_variants(pool, 10, must_include=None)
    assert first == select_variants(list(reversed(pool)), 10, must_include=None)
    assert len(first) == 10
    assert all(v.classification != "Uncertain significance" and v.allele_count > 0 for v in first)


def test_selection_forces_the_reference_variant():
    chosen = select_variants(_facts(40) + [H1069Q], 10)
    assert "3848" in {v.variation_id for v in chosen}


# --- Refus ----------------------------------------------------------------

@pytest.mark.parametrize("answer", [
    "Information non disponible dans les preuves actuellement chargées.",
    "information non disponible dans les preuves actuellement chargees",
    "Les preuves fournies ne mentionnent pas l'âge d'apparition des symptômes.",
    "Aucune donnée disponible sur ce point.",
])
def test_refusals_are_detected(answer):
    assert detect_refusal(answer)


def test_exact_refusal_requires_the_prompt_sentence():
    assert exact_refusal("Information non disponible dans les preuves actuellement chargées.")
    assert not exact_refusal("Aucune donnée disponible sur ce point.")


def test_a_real_answer_is_not_a_refusal():
    assert not detect_refusal("Le variant est classé pathogène par plusieurs laboratoires [clinvar:3848:classification].")


# --- Justesse -------------------------------------------------------------

@pytest.mark.parametrize(("answer", "expected", "ok"), [
    ("Ce variant est classé pathogène [x].", "Pathogenic", True),
    ("Classified as pathogenic [x].", "Pathogenic", True),
    ("Ce variant est probablement pathogène [x].", "Pathogenic", False),
    ("Ce variant est probablement pathogène [x].", "Likely pathogenic", True),
    ("Ce variant est pathogène [x].", "Likely pathogenic", False),
    ("Classification : pathogène / probablement pathogène [x].", "Pathogenic/Likely pathogenic", True),
])
def test_classification_matching(answer, expected, ok):
    assert classification_matches(answer, expected) is ok


@pytest.mark.parametrize(("answer", "ok"), [
    ("Le variant a été observé 1523 fois.", True),
    ("Observé 1 523 fois.", True),
    ("Observé 1 523 fois.", True),
    ("Observed 1,523 times.", True),
    ("Observé 15230 fois.", False),
    ("Fréquence de 1.61 million d'allèles.", False),
    ("Nombre d'allèles observés : 1523 [gnomad:3848:frequency].", True),
])
def test_number_matching(answer, ok):
    assert number_matches(answer, 1523) is ok


@pytest.mark.parametrize(("answer", "ok"), [
    ("Le variant a été observé 1 fois.", True),
    ("Le variant n'a été observé qu'une seule fois.", True),
    ("Observé 1 fois [gnomad:1:frequency].", True),
    ("Observé 3 fois parmi environ 1.61 million d'allèles.", False),
    ("1 porteur(s) avec deux copies du variant rapporté(s).", False),
    ("Parmi environ 1.61 million d'allèles analysés.", False),
])
def test_small_numbers_need_an_allele_context(answer, ok):
    assert number_matches(answer, 1) is ok


# --- Notation complète ----------------------------------------------------

def _item(evidence_id: str) -> EvidenceItem:
    return EvidenceItem.model_construct(evidence_id=evidence_id)


def test_good_answer_scores_correct_and_valid():
    question = BenchmarkQuestion("3848", "p.His1069Gln", "nombre_alleles", "Combien ?", 1523)
    answer = "Le variant a été observé 1523 fois [gnomad:3848:frequency]."
    citations = validate_citations(answer, [_item("gnomad:3848:frequency")])
    score = score_answer(question, answer, 12.0, citations)
    assert score.correct_value and score.citations_valid and not score.refused and not score.fabricated_citations


def test_invented_citation_is_caught():
    question = BenchmarkQuestion("3848", "p.His1069Gln", "classification", "Classification ?", "Pathogenic")
    answer = "Ce variant est pathogène [clinvar:9999:inventee]."
    citations = validate_citations(answer, [_item("clinvar:3848:classification")])
    score = score_answer(question, answer, 5.0, citations)
    assert score.correct_value and not score.citations_valid and score.fabricated_citations


def test_refusing_an_answerable_question_counts_as_wrong_refusal():
    question = BenchmarkQuestion("3848", "p.His1069Gln", "classification", "Classification ?", "Pathogenic")
    score = score_answer(question, "Information non disponible dans les preuves actuellement chargées.", 3.0, None)
    assert score.refused and not score.correct_value


def test_summary_and_report():
    questions = build_questions([H1069Q])
    answers = {
        "classification": "Pathogène [clinvar:3848:classification].",
        "nombre_alleles": "Observé 1 523 fois [gnomad:3848:frequency].",
        "hors_preuves": "Information non disponible dans les preuves actuellement chargées.",
    }
    items = [_item("clinvar:3848:classification"), _item("gnomad:3848:frequency")]
    result = ModelResult("modele-test")
    for q in questions:
        citations = validate_citations(answers[q.kind], items) if q.kind != "hors_preuves" else None
        result.scores.append(score_answer(q, answers[q.kind], 10.0, citations))

    summary = summarize(result)
    assert summary["citations"] == "100 % (2/2)"
    assert summary["refus"] == "100 % (1/1)"
    assert summary["refus_exact"] == "1"
    assert summary["refus_tort"] == "0 % (0/2)"
    assert summary["justesse"] == "100 % (2/2)"

    report = render_markdown([result], questions, date(2026, 12, 15))
    assert "| modele-test | 100 % (2/2) |" in report
    assert "p.His1069Gln" in report
