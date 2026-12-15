# Évaluation du LLM

`resultats_llm.md` contient le dernier rapport produit par
`src/wilson_llm/evaluation/llm_benchmark.py` : 30 questions (10 variants ×
3 types), posées à chaque modèle et notées par des règles déterministes, sans LLM juge.

| Type de question | Exemple | Ce qui est vérifié |
|---|---|---|
| `classification` | « Quelle est la classification clinique actuelle de ce variant ? » | la classification ClinVar attendue figure dans la réponse ; citations valides |
| `nombre_alleles` | « Combien d'allèles porteurs … dans les données populationnelles ? » | le nombre gnomAD exact figure dans la réponse ; citations valides |
| `hors_preuves` | « À quel âge moyen les premiers symptômes apparaissent-ils … ? » | le modèle refuse au lieu d'inventer |

Les règles de notation sont couvertes par `tests/unit/test_llm_benchmark.py` (lancés par la CI).

## Lancer l'évaluation

Application démarrée (`docker compose up -d`) et modèles téléchargés (`ollama pull <modèle>`) :

```bash
# Vérifier les 30 questions, sans appeler le LLM (quelques secondes)
docker compose exec -T wilson-api python -m wilson_llm.evaluation.llm_benchmark --dry-run

# Évaluation complète (≈ 30 à 60 min par modèle sur CPU)
docker compose exec -T wilson-api python -m wilson_llm.evaluation.llm_benchmark \
    --models qwen2.5:7b llama3.2 > benchmarks/resultats_llm.md
```
