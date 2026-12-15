# Wilson ATP7B — comprendre une mutation, sans rien inventer

![CI](https://github.com/vroolivier0-stack/wilson-atp7b-llm/actions/workflows/ci.yml/badge.svg)

La **maladie de Wilson** vient de mutations du gène **ATP7B**, qui sert à évacuer le
cuivre du foie. Il existe des centaines de mutations différentes, et les informations
sur chacune sont éparpillées dans plusieurs bases de données scientifiques.

Cet outil les **rassemble en une seule fiche lisible**, en français, pour une mutation
donnée. Un **assistant IA qui tourne sur l'ordinateur** peut ensuite résumer la fiche
ou répondre à une question, **en citant ses sources et sans rien ajouter**.

> Outil d'exploration pour la recherche et l'enseignement. **Ce n'est pas un dispositif
> médical** : il ne pose aucun diagnostic.

![Fiche de la mutation p.His1069Gln](docs/img/portrait_his1069gln.jpg)

## Ce que montre la fiche

Pour une mutation (ici **p.His1069Gln**, la plus fréquente en Europe), la fiche répond à cinq questions :

1. **Que change la mutation ?** L'acide aminé remplacé, sa taille, sa charge, sa polarité.
2. **Où se situe-t-elle dans la protéine ?** La région touchée, et si cet endroit a été conservé au fil de l'évolution.
3. **Quelles conséquences sont prédites ?** L'avis de plusieurs logiciels de prédiction.
4. **Qu'observe-t-on chez l'humain ?** Combien de fois la mutation a été vue dans la population, et ce qu'en disent les laboratoires.
5. **Que dit la littérature ?** Les résumés d'articles scientifiques, chargés à la demande.

![Position de la mutation dans la protéine](docs/img/position_his1069gln.jpg)

![Observations chez l'humain et classification clinique](docs/img/humain_his1069gln.jpg)

## Comment ça marche

```mermaid
flowchart LR
    S[6 bases publiques<br/>ClinVar, gnomAD, UniProt,<br/>ConSurf, AlphaFold, PubMed] --> C[Le code rassemble<br/>et calcule]
    C --> F[La fiche<br/>affichée]
    C --> IA[L'assistant IA résume<br/>en citant ses sources]
```

1. **Le code fait tout le travail factuel.** Il lit les six bases, retrouve la mutation dans chacune et calcule toutes les valeurs. Rien n'est laissé à l'IA.
2. **La fiche affiche ces faits**, avec la source de chacun.
3. **L'assistant IA ne fait que relier les faits.** Il reçoit la fiche, et rien d'autre. Chaque phrase doit citer sa source, et le programme vérifie automatiquement qu'aucune source n'est inventée. Si l'information n'est pas dans la fiche, il doit répondre : « Information non disponible ».

L'IA est **qwen2.5:7b**, un modèle de langage qui tourne **directement sur l'ordinateur** grâce à [Ollama](https://ollama.com) : aucune donnée n'est envoyée sur Internet, et il n'y a aucun abonnement à payer.

Plus de détails techniques : [`docs/architecture.md`](docs/architecture.md).

## L'assistant est-il fiable ? On l'a mesuré

Un script pose automatiquement **30 questions** à l'IA, sur 10 mutations : la classification
clinique, le nombre de fois où la mutation a été observée, et une question **piège** dont la
réponse n'est pas dans la fiche (par exemple l'âge d'apparition des symptômes). Chaque réponse est
corrigée automatiquement par des règles fixes.

| | **qwen2.5:7b** (retenu) | llama3.2 |
|---|---|---|
| Réponses justes | **95 %** | 80 % |
| Refuse de répondre aux questions pièges | **100 %** | 20 % |
| Cite ses sources | **90 %** | 5 % |
| Sources inventées | **0** | 0 |
| Temps par réponse (ordinateur sans carte graphique) | 62 s | 33 s |

**En clair** : llama3.2 est deux fois plus rapide, mais il répond 8 fois sur 10 à des questions
dont la réponse n'est pas dans les données, et il ne cite presque jamais ses sources. Pour un outil
de santé, c'est rédhibitoire. qwen2.5:7b est donc le modèle retenu.

Méthode et détail question par question : [`benchmarks/`](benchmarks/README.md).

## Lancer le projet

Il faut **Docker**, **[Ollama](https://ollama.com)** et les fichiers de données publiques
(où les télécharger : [`data/README.md`](data/README.md)).

```bash
ollama pull qwen2.5:7b          # télécharger le modèle d'IA (une seule fois)
docker compose up -d --build    # lancer l'application
```

Puis ouvrir **http://localhost:8501**.

## Tests

```bash
pip install -r requirements.txt && pip install -e . --no-deps
pytest -q
```

Les tests vérifient la lecture des données, l'identification des mutations, la construction des
fiches et les règles de correction de l'évaluation. Ils tournent automatiquement sur GitHub à chaque
modification et n'ont besoin ni des données ni de l'IA.

## Limites

- **72 mutations** étudiées, issues de 76 fiches ClinVar sélectionnées.
- L'IA est **lente sans carte graphique** : environ une minute par réponse.
- L'environnement électrique est calculé sur la protéine **normale**, pas sur la protéine mutée.
- Seuls les **résumés** des articles sont lus, jamais l'article complet.
- Les prédictions des logiciels restent des **prédictions**, pas des mesures en laboratoire.

## Licence

Code sous licence [MIT](LICENSE). Les données publiques utilisées restent soumises à leurs propres conditions.
