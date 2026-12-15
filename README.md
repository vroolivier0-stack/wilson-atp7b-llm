# Wilson ATP7B — assistant LLM local pour l'exploration des variants

Outil qui rassemble, pour un variant du gène **ATP7B** (maladie de Wilson), les
preuves disponibles dans les bases publiques, les traduit en un **portrait
biologique lisible**, puis laisse un **LLM local** les relier en une synthèse
courte dont **chaque affirmation cite sa source**.

> Outil d'exploration de preuves destiné à la recherche et à l'enseignement.
> **Ce n'est pas un dispositif médical** et il ne produit aucun diagnostic.

![CI](https://github.com/vroolivier0-stack/wilson-atp7b-llm/actions/workflows/ci.yml/badge.svg)

![Portrait du variant p.His1069Gln](docs/img/portrait_his1069gln.jpg)

## Ce que fait l'outil

Pour un variant donné (ex. `p.His1069Gln`, le variant le plus fréquent en Europe),
le dashboard affiche un portrait en cinq questions :

1. **Que change la mutation ?** Masse, volume, polarité, scores de Grantham et BLOSUM62.
2. **Où se situe-t-elle dans la protéine ?** Conservation (phyloP, ConSurf), domaine fonctionnel, fiabilité de la structure AlphaFold (pLDDT), potentiel électrostatique.
3. **Quelles conséquences sont prédites ?** CADD, REVEL, SIFT, PolyPhen, signal d'épissage (SpliceAI, Pangolin).
4. **Qu'observe-t-on chez l'humain ?** Fréquences gnomAD par population, classification ClinVar.
5. **Que dit la littérature ?** Résumés PubMed chargés à la demande.

Un assistant LLM peut ensuite **synthétiser le portrait** ou **répondre à une question**,
uniquement à partir de ces preuves.

## Choix techniques

- **Les faits sont déterministes, le LLM ne fait que les relier.** Tous les seuils
  et interprétations (CADD, REVEL, pLDDT…) sont calculés par le code. Le LLM
  reçoit un portrait déjà interprété et n'a pas le droit d'ajouter de connaissance extérieure.
- **Citations vérifiées automatiquement.** Chaque phrase doit citer un identifiant de
  preuve `[evidence_id]`. Une citation inventée, ou une synthèse sans aucune
  citation alors que des preuves existaient, est déclarée invalide.
- **LLM 100 % local, sans clé API.** Le modèle tourne avec [Ollama](https://ollama.com) :
  aucune donnée ne quitte la machine et il n'y a aucun coût d'appel.
- **Un modèle choisi sur des tests, pas a priori.** Sur les mêmes preuves,
  `llama3.2` (3B) ignorait les citations malgré les consignes, alors que
  `qwen2.5:7b` citait correctement ses sources sans en inventer. C'est ce dernier qui est retenu.
- **Identité génomique avant tout.** Chaque variant est identifié par sa position
  génomique (GRCh38), jamais par sa seule notation protéique. Un garde-fou sur
  les rsID évite de confondre deux substitutions différentes à la même position.
- **Affichage immédiat, LLM à la demande.** Le portrait s'affiche tout de suite ;
  la synthèse n'est lancée que sur clic et s'affiche au fil de l'eau (streaming).
- **Configuration contractuelle.** `configs/pipeline.yaml` est validé strictement :
  une clé inconnue ou une référence biologique manquante arrête le démarrage.

## Architecture

```mermaid
flowchart LR
    S[ClinVar · gnomAD · UniProt<br/>ConSurf · AlphaFold · PubMed] --> I[Ingestion]
    I --> N[Normalisation<br/>identité génomique]
    N --> E[Preuves citables<br/>+ interprétation déterministe]
    E --> A[API FastAPI]
    A --> L[(Ollama<br/>qwen2.5:7b)]
    A --> D[Dashboard Streamlit]
```

Trois conteneurs Docker : l'**API** (FastAPI, port 8000), le **dashboard**
(Streamlit, port 8501) et un petit relais réseau vers Ollama, qui tourne sur la
machine hôte. Détail des modules et des garde-fous : [`docs/architecture.md`](docs/architecture.md).

## Démarrage rapide

**Prérequis** : Docker, [Ollama](https://ollama.com) installé sur la machine hôte, et les
données sources (voir [`data/README.md`](data/README.md)).

```bash
# 1. Télécharger le modèle (une seule fois)
ollama pull qwen2.5:7b

# 2. Placer les données dans ~/data/wilson_llm/raw/ (cf. data/README.md)

# 3. Lancer l'application
docker compose up -d --build
```

Puis ouvrir **http://localhost:8501**.

## Tests

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt && pip install -e . --no-deps
ruff check src tests scripts
pytest -q
```

Les tests unitaires (normalisation des variants, ingestion ClinVar, construction
des preuves) n'ont besoin ni des données réelles ni d'Ollama. Ils sont lancés
automatiquement par la CI GitHub Actions à chaque push.

## Évaluation du LLM

Un script pose automatiquement **30 questions** (10 variants × 3 types) à un ou
plusieurs modèles et note chaque réponse avec des règles déterministes, sans LLM juge :

- **citations valides** : chaque fait cite une preuve existante, aucune citation inventée ;
- **justesse** : la classification ClinVar ou le nombre d'allèles gnomAD attendu figure dans la réponse ;
- **refus corrects** : face à une question dont la réponse n'est pas dans les preuves, le modèle refuse au lieu d'inventer ;
- **temps de réponse** par modèle.

Méthode, commandes et résultats : [`benchmarks/`](benchmarks/README.md).

## Changer de modèle

Le modèle est un simple réglage de `configs/pipeline.yaml` :

```yaml
llm:
  provider: ollama
  model_name: qwen2.5:7b
  temperature: 0.0
```

Sur un processeur sans carte graphique, `qwen2.5:7b` met environ **45 à 110 secondes**
pour une synthèse complète. Un modèle plus petit est plus rapide mais doit être
revalidé sur le respect des citations.

## Limites

- Corpus de démonstration : **72 variants** ATP7B issus de 76 fiches ClinVar curées.
- Le potentiel électrostatique décrit la protéine **de référence** uniquement,
  jamais l'effet du mutant.
- La littérature se limite aux **résumés** PubMed, jamais au texte intégral.
- Les prédictions in silico restent des prédictions, pas des mesures expérimentales.
- Les données sources ne sont pas redistribuées : chacune garde ses propres conditions.

## Licence

Code sous licence [MIT](LICENSE). Les données externes restent soumises à leurs propres licences.
