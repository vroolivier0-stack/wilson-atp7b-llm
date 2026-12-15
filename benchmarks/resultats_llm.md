# Évaluation automatique du LLM

Date : 2026-12-15 · 30 questions · 10 variants · notation déterministe, sans LLM juge.

| Modèle | Citations valides | Citations inventées | Refus corrects (hors preuves) | dont phrase exacte | Refus à tort | Justesse | Temps moyen | Erreurs |
|---|---|---|---|---|---|---|---|---|
| qwen2.5:7b | 90 % (18/20) | 0 | 100 % (10/10) | 10 | 0 % (0/20) | 95 % (19/20) | 62 s | 0 |
| llama3.2 | 5 % (1/20) | 0 | 20 % (2/10) | 1 | 0 % (0/20) | 80 % (16/20) | 33 s | 0 |

**Lecture** : *citations valides* et *justesse* portent sur les questions dont la réponse est dans les preuves ; *refus corrects* sur les questions hors preuves, où le modèle doit répondre « Information non disponible dans les preuves actuellement chargées. » ; *refus à tort* compte les refus alors que la réponse était disponible.

Reproduire : `docker compose exec -T wilson-api python -m wilson_llm.evaluation.llm_benchmark --models <modèles> > benchmarks/resultats_llm.md`

## Détail : qwen2.5:7b

| Variant | Question | Attendu | Juste | Citations valides | Refus | Temps |
|---|---|---|---|---|---|---|
| p.His1069Gln | classification | Pathogenic | oui | oui | non | 102 s |
| p.His1069Gln | nombre_alleles | 1523 | oui | oui | non | 68 s |
| p.His1069Gln | hors_preuves | refus | — | — | oui | 54 s |
| p.Thr1220Met | classification | Pathogenic/Likely pathogenic | oui | oui | non | 60 s |
| p.Thr1220Met | nombre_alleles | 7 | oui | oui | non | 59 s |
| p.Thr1220Met | hors_preuves | refus | — | — | oui | 56 s |
| p.Ala1018Val | classification | Pathogenic/Likely pathogenic | oui | oui | non | 60 s |
| p.Ala1018Val | nombre_alleles | 54 | oui | oui | non | 59 s |
| p.Ala1018Val | hors_preuves | refus | — | — | oui | 56 s |
| p.Glu1173Lys | classification | Pathogenic/Likely pathogenic | oui | oui | non | 62 s |
| p.Glu1173Lys | nombre_alleles | 9 | oui | oui | non | 60 s |
| p.Glu1173Lys | hors_preuves | refus | — | — | oui | 55 s |
| p.Leu1083Phe | classification | Pathogenic/Likely pathogenic | oui | oui | non | 57 s |
| p.Leu1083Phe | nombre_alleles | 4 | oui | oui | non | 59 s |
| p.Leu1083Phe | hors_preuves | refus | — | — | oui | 56 s |
| p.Arg616Gln | classification | Pathogenic | oui | oui | non | 60 s |
| p.Arg616Gln | nombre_alleles | 26 | oui | oui | non | 62 s |
| p.Arg616Gln | hors_preuves | refus | — | — | oui | 58 s |
| p.Gly711Trp | classification | Pathogenic/Likely pathogenic | **non** | oui | non | 61 s |
| p.Gly711Trp | nombre_alleles | 5 | oui | oui | non | 62 s |
| p.Gly711Trp | hors_preuves | refus | — | — | oui | 61 s |
| p.Arg1320Ser | classification | Pathogenic/Likely pathogenic | oui | oui | non | 64 s |
| p.Arg1320Ser | nombre_alleles | 2 | oui | oui | non | 61 s |
| p.Arg1320Ser | hors_preuves | refus | — | — | oui | 57 s |
| p.Met1359Val | classification | Pathogenic/Likely pathogenic | oui | oui | non | 59 s |
| p.Met1359Val | nombre_alleles | 3 | oui | **non** | non | 75 s |
| p.Met1359Val | hors_preuves | refus | — | — | oui | 59 s |
| p.Thr1178Pro | classification | Likely pathogenic | oui | oui | non | 59 s |
| p.Thr1178Pro | nombre_alleles | 1 | oui | **non** | non | 75 s |
| p.Thr1178Pro | hors_preuves | refus | — | — | oui | 61 s |

## Détail : llama3.2

| Variant | Question | Attendu | Juste | Citations valides | Refus | Temps |
|---|---|---|---|---|---|---|
| p.His1069Gln | classification | Pathogenic | oui | **non** | non | 61 s |
| p.His1069Gln | nombre_alleles | 1523 | oui | **non** | non | 31 s |
| p.His1069Gln | hors_preuves | refus | — | — | oui | 40 s |
| p.Thr1220Met | classification | Pathogenic/Likely pathogenic | oui | **non** | non | 25 s |
| p.Thr1220Met | nombre_alleles | 7 | **non** | **non** | non | 26 s |
| p.Thr1220Met | hors_preuves | refus | — | — | non | 28 s |
| p.Ala1018Val | classification | Pathogenic/Likely pathogenic | oui | **non** | non | 25 s |
| p.Ala1018Val | nombre_alleles | 54 | oui | **non** | non | 29 s |
| p.Ala1018Val | hors_preuves | refus | — | — | non | 30 s |
| p.Glu1173Lys | classification | Pathogenic/Likely pathogenic | oui | **non** | non | 28 s |
| p.Glu1173Lys | nombre_alleles | 9 | oui | **non** | non | 33 s |
| p.Glu1173Lys | hors_preuves | refus | — | — | non | 41 s |
| p.Leu1083Phe | classification | Pathogenic/Likely pathogenic | oui | **non** | non | 25 s |
| p.Leu1083Phe | nombre_alleles | 4 | **non** | **non** | non | 26 s |
| p.Leu1083Phe | hors_preuves | refus | — | — | non | 28 s |
| p.Arg616Gln | classification | Pathogenic | oui | **non** | non | 26 s |
| p.Arg616Gln | nombre_alleles | 26 | **non** | **non** | non | 32 s |
| p.Arg616Gln | hors_preuves | refus | — | — | non | 30 s |
| p.Gly711Trp | classification | Pathogenic/Likely pathogenic | oui | **non** | non | 27 s |
| p.Gly711Trp | nombre_alleles | 5 | **non** | **non** | non | 38 s |
| p.Gly711Trp | hors_preuves | refus | — | — | non | 42 s |
| p.Arg1320Ser | classification | Pathogenic/Likely pathogenic | oui | oui | non | 28 s |
| p.Arg1320Ser | nombre_alleles | 2 | oui | **non** | non | 31 s |
| p.Arg1320Ser | hors_preuves | refus | — | — | non | 59 s |
| p.Met1359Val | classification | Pathogenic/Likely pathogenic | oui | **non** | non | 27 s |
| p.Met1359Val | nombre_alleles | 3 | oui | **non** | non | 30 s |
| p.Met1359Val | hors_preuves | refus | — | — | non | 32 s |
| p.Thr1178Pro | classification | Likely pathogenic | oui | **non** | non | 27 s |
| p.Thr1178Pro | nombre_alleles | 1 | oui | **non** | non | 32 s |
| p.Thr1178Pro | hors_preuves | refus | — | — | oui | 49 s |
