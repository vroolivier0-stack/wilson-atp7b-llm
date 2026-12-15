# Architecture

Principe directeur : **les faits sont calculés par du code déterministe, le LLM
ne fait que les relier.** Chaque affirmation de la synthèse doit citer une
preuve existante ; une citation inventée ou absente invalide la synthèse.

```mermaid
flowchart LR
    subgraph Sources
        CV[ClinVar]
        GN[gnomAD]
        UP[UniProt / EBI Proteins API]
        CS[ConSurf]
        AF[AlphaFold + APBS]
        PM[PubMed]
    end
    ING[ingestion/] --> NORM[normalization/]
    Sources --> ING
    NORM --> EVI[evidence/]
    EVI --> ORCH[orchestration/]
    ORCH --> GEN[generation/]
    GEN --> LLM[(Ollama<br/>qwen2.5:7b local)]
    ORCH --> API[FastAPI :8000]
    GEN --> API
    API --> UI[Streamlit :8501]
```

## Paquets (`src/wilson_llm/`)

| Paquet | Rôle |
|---|---|
| `ingestion/` | Lecture et validation de chaque source brute (ClinVar, gnomAD, UniProt, ConSurf, structure, PubMed). Aucune interprétation à ce stade. |
| `normalization/` | Résolution de l'**identité génomique** de chaque variant (GRCh38). L'identité n'est jamais déduite de la seule notation protéique ; un garde-fou sur les rsID évite de confondre deux substitutions à la même position. |
| `domain/` | Modèles Pydantic : identités, preuves, contexte du résidu, portrait biologique. Aucune logique métier. |
| `evidence/` | Construction des `EvidenceItem` citables (identifiant stable, source, provenance, granularité variant/résidu) et interprétation **déterministe** des scores (seuils usuels CADD, REVEL, SIFT, PolyPhen, SpliceAI, pLDDT…). |
| `orchestration/` | État du pipeline chargé une fois au démarrage, résolution d'un variant, appels à la demande (domaines UniProt, littérature, LLM). |
| `generation/` | Interface `LLMProvider` (Ollama par défaut, Anthropic en option), construction du prompt, validation des citations. |
| `serving/` | API FastAPI et dashboard Streamlit, qui ne parle qu'à l'API. |

## Garde-fous

- **Citations vérifiées** : `generation/citations.py` refuse une synthèse qui
  cite un identifiant inexistant, ou qui ne cite rien alors que des preuves
  étaient disponibles.
- **Pas de causalité implicite** : le prompt système (`prompts/answer_system.txt`)
  interdit de transformer une association en causalité (conservation,
  prédiction in silico, électrostatique de la protéine de référence…).
- **Configuration contractuelle** : `configs/pipeline.yaml` est obligatoire et
  refuse toute clé inconnue ; une faute de frappe ne fait jamais tourner le
  pipeline avec une mauvaise valeur biologique.
- **Résolution et génération séparées** : le portrait s'affiche immédiatement ;
  la synthèse LLM n'est lancée que sur demande et s'affiche au fil de l'eau.

## Routes de l'API

| Méthode | Route | Rôle |
|---|---|---|
| GET | `/health`, `/info` | État du service, modèle utilisé |
| GET | `/variants` | Liste des variants du corpus |
| POST | `/resolve` | Portrait complet d'un variant |
| POST | `/literature` | Résumés PubMed d'un variant |
| POST | `/citations/validate` | Vérification des citations d'un texte |
| POST | `/synthesis/stream` | Synthèse LLM en flux |
| POST | `/answer/stream` | Réponse LLM à une question, en flux |
