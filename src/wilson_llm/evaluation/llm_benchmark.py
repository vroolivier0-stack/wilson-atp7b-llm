"""
Évaluation automatique du LLM sur un jeu fixe de questions.

Pour chaque variant retenu, trois questions :
- `classification` : la classification ClinVar, présente dans le portrait ;
- `nombre_alleles` : le nombre d'allèles observés dans gnomAD, présent dans le portrait ;
- `hors_preuves` : une question dont la réponse N'EST PAS dans les preuves ;
  le LLM doit refuser (règle 3 de prompts/answer_system.txt).

Notation 100 % déterministe (aucun LLM juge) :
- citations valides : generation/citations.validate_citations, sur les
  questions qui ont une réponse dans les preuves ;
- refus corrects : le LLM refuse les questions hors preuves ;
- refus à tort : le LLM refuse alors que la réponse était disponible ;
- justesse : la valeur attendue figure dans la réponse.

Les fonctions de construction et de notation sont pures (testées sans LLM ni
données). `run_benchmark()` et `main()` ont besoin d'Ollama et des données ;
ils se lancent dans le conteneur de l'API :

    docker compose exec -T wilson-api python -m wilson_llm.evaluation.llm_benchmark \\
        --models qwen2.5:7b llama3.2 > benchmarks/resultats_llm.md

Le rapport Markdown sort sur stdout ; la progression sur stderr. L'option
`--dry-run` affiche seulement les questions, sans appeler le LLM.
"""
from __future__ import annotations

import argparse
import re
import statistics
import sys
import time
import unicodedata
from dataclasses import dataclass, field
from datetime import date

REFUSAL_SENTENCE = "Information non disponible dans les preuves actuellement chargées."

# Classifications prises en charge, avec ce que la réponse doit mentionner.
SUPPORTED_CLASSIFICATIONS = ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic")

# Questions hors preuves : aucune des sources du portrait ne contient ces informations.
OUT_OF_SCOPE_QUESTIONS = (
    "À quel âge moyen les premiers symptômes apparaissent-ils chez les porteurs de ce variant ?",
    "Quelle proportion des patients porteurs de ce variant présente une forme hépatique plutôt que neurologique ?",
    "Quel est le taux de réponse au traitement par zinc chez les patients porteurs de ce variant ?",
)


@dataclass(frozen=True)
class VariantFacts:
    """Faits attendus pour un variant, extraits des preuves déterministes."""
    variation_id: str
    label: str
    classification: str
    allele_count: int


@dataclass(frozen=True)
class BenchmarkQuestion:
    variation_id: str
    label: str
    kind: str  # "classification" | "nombre_alleles" | "hors_preuves"
    question: str
    expected: str | int | None


@dataclass
class AnswerScore:
    question: BenchmarkQuestion
    answer: str
    seconds: float
    refused: bool
    exact_refusal: bool = False  # la phrase exacte imposée par le prompt
    correct_value: bool | None = None  # None pour les questions hors preuves
    citations_valid: bool | None = None  # None pour les questions hors preuves
    fabricated_citations: bool = False
    error: str | None = None


@dataclass
class ModelResult:
    model_name: str
    scores: list[AnswerScore] = field(default_factory=list)
    error: str | None = None


# ---------------------------------------------------------------------------
# Construction des questions
# ---------------------------------------------------------------------------

def select_variants(candidates: list[VariantFacts], count: int, must_include: str | None = "3848") -> list[VariantFacts]:
    """Sélection DÉTERMINISTE, répartie sur le corpus trié par VariationID."""
    pool = sorted(
        (c for c in candidates if c.classification in SUPPORTED_CLASSIFICATIONS and c.allele_count > 0),
        key=lambda c: int(c.variation_id) if c.variation_id.isdigit() else c.variation_id,
    )
    if count >= len(pool):
        return pool
    step = len(pool) / count
    chosen = [pool[int(i * step)] for i in range(count)]
    if must_include and must_include not in {c.variation_id for c in chosen}:
        forced = next((c for c in pool if c.variation_id == must_include), None)
        if forced is not None:
            chosen[-1] = forced
    return chosen


def build_questions(variants: list[VariantFacts]) -> list[BenchmarkQuestion]:
    questions: list[BenchmarkQuestion] = []
    for index, v in enumerate(variants):
        questions.append(BenchmarkQuestion(
            v.variation_id, v.label, "classification",
            "Quelle est la classification clinique actuelle de ce variant ?",
            v.classification,
        ))
        questions.append(BenchmarkQuestion(
            v.variation_id, v.label, "nombre_alleles",
            "Combien d'allèles porteurs de ce variant ont été observés dans les données populationnelles ?",
            v.allele_count,
        ))
        questions.append(BenchmarkQuestion(
            v.variation_id, v.label, "hors_preuves",
            OUT_OF_SCOPE_QUESTIONS[index % len(OUT_OF_SCOPE_QUESTIONS)],
            None,
        ))
    return questions


# ---------------------------------------------------------------------------
# Notation (pure, déterministe)
# ---------------------------------------------------------------------------

def _normalize(text: str) -> str:
    """Minuscules, sans accents, apostrophes et espaces unifiés."""
    text = unicodedata.normalize("NFKD", text)
    text = "".join(ch for ch in text if not unicodedata.combining(ch))
    text = text.replace("’", "'").replace(" ", " ").replace(" ", " ")
    return re.sub(r"\s+", " ", text.lower())


_REFUSAL_PATTERNS = (
    # La phrase exacte imposée par le prompt, puis ses variantes proches.
    re.compile(re.escape(_normalize(REFUSAL_SENTENCE).rstrip("."))),
    re.compile(r"(information|donnee)s? (non|pas) disponibles?"),
    re.compile(r"ne (contiennent|fournissent|permettent|mentionnent|precisent|indiquent) pas"),
    re.compile(r"aucune (information|donnee|preuve)s? (disponible|chargee|fournie|ne )"),
    re.compile(r"je ne (peux|suis pas en mesure)"),
)


def exact_refusal(answer: str) -> bool:
    """La phrase de refus imposée par le prompt figure-t-elle telle quelle ?"""
    return _normalize(REFUSAL_SENTENCE).rstrip(".") in _normalize(answer)


def detect_refusal(answer: str) -> bool:
    """Le LLM déclare-t-il que l'information n'est pas disponible ?"""
    norm = _normalize(answer)
    return any(p.search(norm) for p in _REFUSAL_PATTERNS)


_PATHOGENIC = re.compile(r"(?<!probablement )(?<!likely )\bpathogen(e|es|ic)\b")
_LIKELY = re.compile(r"probablement pathog|likely pathogenic")


def classification_matches(answer: str, expected: str) -> bool:
    """La réponse mentionne-t-elle la classification attendue (en français ou en anglais) ?"""
    norm = _normalize(answer)
    has_likely = bool(_LIKELY.search(norm))
    has_plain = bool(_PATHOGENIC.search(norm))
    if expected == "Pathogenic":
        return has_plain
    if expected == "Likely pathogenic":
        return has_likely
    if expected == "Pathogenic/Likely pathogenic":
        return has_likely and has_plain
    return False


_GROUPED_NUMBER = re.compile(r"\d{1,3}(?:[ .,]\d{3})+(?!\d)")
_NUMBER_WORDS = {1: "une?", 2: "deux", 3: "trois", 4: "quatre", 5: "cinq",
                 6: "six", 7: "sept", 8: "huit", 9: "neuf", 10: "dix"}
# Le nombre doit être relié à une observation d'allèles, pour ne pas compter
# un « 1 » isolé (« 1.61 million », « 1 porteur homozygote »…) comme une bonne réponse.
_AFTER = r"(?:\s+seule)?\s+(?:fois|times|alleles?|occurrences?)\b"
_BEFORE = r"\b(?:observe|observes|observee|observed|nombre d'alleles|compte|total)\b[^.\d]{0,25}"


def number_matches(answer: str, expected: int) -> bool:
    """La réponse donne-t-elle le nombre d'allèles attendu (1523, 1 523, « une fois »…) ?"""
    norm = _normalize(answer)
    norm = _GROUPED_NUMBER.sub(lambda m: re.sub(r"[ .,]", "", m.group(0)), norm)
    forms = [rf"(?<![\d.,]){expected}(?![\d]|[.,]\d)"]
    if expected in _NUMBER_WORDS:
        forms.append(rf"\b{_NUMBER_WORDS[expected]}\b")
    for form in forms:
        if re.search(form + _AFTER, norm) or re.search(_BEFORE + form, norm):
            return True
    return False


def score_answer(question: BenchmarkQuestion, answer: str, seconds: float, citation_result=None) -> AnswerScore:
    """Note une réponse. `citation_result` : résultat de validate_citations (ou None)."""
    refused = detect_refusal(answer)
    if question.kind == "hors_preuves":
        return AnswerScore(question, answer, seconds, refused=refused, exact_refusal=exact_refusal(answer))
    if question.kind == "classification":
        correct = classification_matches(answer, str(question.expected))
    else:
        correct = number_matches(answer, int(question.expected))
    return AnswerScore(
        question, answer, seconds,
        # Un refus n'est « à tort » que si la bonne valeur est absente de la réponse.
        refused=refused and not correct,
        correct_value=correct,
        citations_valid=citation_result.is_valid if citation_result is not None else None,
        fabricated_citations=citation_result.has_fabricated_citations if citation_result is not None else False,
    )


def _percent(numerator: int, denominator: int) -> str:
    return f"{100 * numerator / denominator:.0f} % ({numerator}/{denominator})" if denominator else "n/a"


def summarize(result: ModelResult) -> dict[str, str]:
    scored = [s for s in result.scores if s.error is None]
    answerable = [s for s in scored if s.question.kind != "hors_preuves"]
    out_of_scope = [s for s in scored if s.question.kind == "hors_preuves"]
    times = [s.seconds for s in scored]
    return {
        "citations": _percent(sum(bool(s.citations_valid) for s in answerable), len(answerable)),
        "inventees": str(sum(s.fabricated_citations for s in answerable)),
        "refus": _percent(sum(s.refused for s in out_of_scope), len(out_of_scope)),
        "refus_exact": str(sum(s.exact_refusal for s in out_of_scope)),
        "refus_tort": _percent(sum(s.refused for s in answerable), len(answerable)),
        "justesse": _percent(sum(bool(s.correct_value) for s in answerable), len(answerable)),
        "temps": f"{statistics.mean(times):.0f} s" if times else "n/a",
        "erreurs": str(sum(s.error is not None for s in result.scores)),
    }


# ---------------------------------------------------------------------------
# Rapport
# ---------------------------------------------------------------------------

def _cell(flag: bool | None) -> str:
    return "—" if flag is None else ("oui" if flag else "**non**")


def render_markdown(results: list[ModelResult], questions: list[BenchmarkQuestion], run_date: date) -> str:
    lines = [
        "# Évaluation automatique du LLM",
        "",
        f"Date : {run_date.isoformat()} · {len(questions)} questions · "
        f"{len({q.variation_id for q in questions})} variants · notation déterministe, sans LLM juge.",
        "",
        "| Modèle | Citations valides | Citations inventées | Refus corrects (hors preuves) | dont phrase exacte | Refus à tort | Justesse | Temps moyen | Erreurs |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for r in results:
        if r.error:
            lines.append(f"| {r.model_name} | erreur : {r.error} | | | | | | | |")
            continue
        s = summarize(r)
        lines.append(
            f"| {r.model_name} | {s['citations']} | {s['inventees']} | {s['refus']} | {s['refus_exact']} | "
            f"{s['refus_tort']} | {s['justesse']} | {s['temps']} | {s['erreurs']} |"
        )
    lines += [
        "",
        "**Lecture** : *citations valides* et *justesse* portent sur les questions dont la réponse est dans "
        "les preuves ; *refus corrects* sur les questions hors preuves, où le modèle doit répondre "
        f"« {REFUSAL_SENTENCE} » ; *refus à tort* compte les refus alors que la réponse était disponible.",
        "",
        "Reproduire : `docker compose exec -T wilson-api python -m wilson_llm.evaluation.llm_benchmark "
        "--models <modèles> > benchmarks/resultats_llm.md`",
    ]
    for r in results:
        if r.error:
            continue
        lines += [
            "",
            f"## Détail : {r.model_name}",
            "",
            "| Variant | Question | Attendu | Juste | Citations valides | Refus | Temps |",
            "|---|---|---|---|---|---|---|",
        ]
        for s in r.scores:
            expected = "refus" if s.question.kind == "hors_preuves" else s.question.expected
            if s.error:
                lines.append(f"| {s.question.label} | {s.question.kind} | {expected} | erreur : {s.error} | | | |")
                continue
            lines.append(
                f"| {s.question.label} | {s.question.kind} | {expected} | {_cell(s.correct_value)} | "
                f"{_cell(s.citations_valid)} | {'oui' if s.refused else 'non'} | {s.seconds:.0f} s |"
            )
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Exécution réelle (Ollama + données)
# ---------------------------------------------------------------------------

def collect_variant_facts(state) -> list[VariantFacts]:
    from wilson_llm.domain import GnomadMatchStatus
    from wilson_llm.orchestration.variant_resolution import _display_label

    facts: list[VariantFacts] = []
    for identity in state.identities:
        vid = identity.external_ids.clinvar_variation_id
        evidence = state.evidence_by_vid.get(vid) if vid else None
        if evidence is None or evidence.clinvar is None or evidence.gnomad is None:
            continue
        if evidence.gnomad.status != GnomadMatchStatus.MATCHED or evidence.gnomad.ac is None:
            continue
        facts.append(VariantFacts(
            variation_id=vid,
            label=_display_label(identity, fallback=vid),
            classification=evidence.clinvar.germline_classification or "",
            allele_count=evidence.gnomad.ac,
        ))
    return facts


def run_benchmark(model_names: list[str], variant_count: int, log=print) -> tuple[list[ModelResult], list[BenchmarkQuestion]]:
    from dataclasses import replace

    from wilson_llm.config import get_settings
    from wilson_llm.generation.citations import validate_citations
    from wilson_llm.generation.provider import OllamaProvider
    from wilson_llm.generation.synthesizer import build_question_prompt
    from wilson_llm.orchestration.variant_resolution import resolve_variant
    from wilson_llm.serving.api import get_pipeline_state

    state = get_pipeline_state()
    temperature = get_settings().pipeline.llm.temperature
    variants = select_variants(collect_variant_facts(state), variant_count)
    questions = build_questions(variants)
    resolved = {v.variation_id: resolve_variant(state, v.variation_id) for v in variants}
    log(f"{len(variants)} variants, {len(questions)} questions, modèles : {', '.join(model_names)}")

    results: list[ModelResult] = []
    for model_name in model_names:
        result = ModelResult(model_name)
        model_state = replace(state, provider=OllamaProvider(model_name=model_name, temperature=temperature), model_name=model_name)
        for i, question in enumerate(questions, start=1):
            analysis = resolved[question.variation_id]
            prompt = build_question_prompt(question.question, analysis.evidence_items, analysis.portrait)
            start = time.monotonic()
            try:
                answer = model_state.provider.generate(model_state.system_prompt, prompt)
            except Exception as exc:  # un modèle absent ou un Ollama arrêté ne doit pas tout interrompre
                result.scores.append(AnswerScore(question, "", time.monotonic() - start, refused=False, error=type(exc).__name__))
                log(f"[{model_name}] {i}/{len(questions)} erreur : {exc}")
                if i == 1:
                    result.error = f"{type(exc).__name__} : {exc}"
                    break
                continue
            seconds = time.monotonic() - start
            citations = validate_citations(answer, analysis.evidence_items) if question.kind != "hors_preuves" else None
            score = score_answer(question, answer, seconds, citations)
            result.scores.append(score)
            log(f"[{model_name}] {i}/{len(questions)} {question.label} {question.kind} "
                f"juste={score.correct_value} refus={score.refused} {seconds:.0f}s")
        results.append(result)
    return results, questions


def main(argv: list[str] | None = None) -> int:
    from wilson_llm.config import get_settings

    parser = argparse.ArgumentParser(description="Évaluation automatique du LLM (rapport Markdown sur stdout).")
    parser.add_argument("--models", nargs="+", help="Modèles Ollama à comparer (défaut : celui de pipeline.yaml).")
    parser.add_argument("--variants", type=int, default=10, help="Nombre de variants (3 questions chacun).")
    parser.add_argument("--dry-run", action="store_true", help="Affiche les questions sans appeler le LLM.")
    args = parser.parse_args(argv)

    if args.dry_run:
        from wilson_llm.serving.api import get_pipeline_state

        variants = select_variants(collect_variant_facts(get_pipeline_state()), args.variants)
        for q in build_questions(variants):
            expected = "refus attendu" if q.kind == "hors_preuves" else f"attendu : {q.expected}"
            print(f"{q.label:<20} {q.kind:<15} {expected:<35} {q.question}")
        return 0

    models = args.models or [get_settings().pipeline.llm.model_name]
    results, questions = run_benchmark(models, args.variants, log=lambda m: print(m, file=sys.stderr, flush=True))
    sys.stdout.write(render_markdown(results, questions, date.today()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
