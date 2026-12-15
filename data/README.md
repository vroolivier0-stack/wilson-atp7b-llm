# Données

Aucune donnée n'est versionnée dans ce dépôt : chaque source garde ses propres
conditions d'utilisation. Les fichiers sont à placer **hors du dépôt**, dans
`~/data/wilson_llm/raw/` (chemin monté en lecture seule par `docker-compose.yml`).

| Fichier attendu dans `raw/` | Source | Obligatoire |
|---|---|---|
| `Variants cliniques (core dataset)/` : exports `clinvar_result*.txt` (un sous-dossier par domaine structural) | [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), recherche ATP7B, export « Tabular (text) » | Oui |
| `gnomAD.csv` | [gnomAD browser](https://gnomad.broadinstitute.org/gene/ENSG00000123191?dataset=gnomad_r4) v4.1, gène ATP7B, export CSV | Oui |
| `ATP7B_Wilson_1_consurf_grades.txt` | [ConSurf](https://consurf.tau.ac.il/), grades de conservation pour P35670 | Non |
| `AF-P35670-F1-model_v6.pdb` | [AlphaFold DB](https://alphafold.ebi.ac.uk/entry/P35670), modèle de P35670 | Non |
| `atp7b_variants_annotation.json.json` | [EBI Proteins API](https://www.ebi.ac.uk/proteins/api/doc/), endpoint `variation` pour P35670 | Non |
| `5a4dqywn-pot.dx` | Potentiel électrostatique calculé avec [APBS](https://www.poissonboltzmann.org/) sur la structure AlphaFold | Non |

Références biologiques vérifiées (voir `configs/pipeline.yaml`) : UniProt
P35670 (1465 acides aminés), transcrits NM_000053.4 (ClinVar) et
ENST00000242839.10 (gnomAD), assemblage GRCh38.

Les sources optionnelles enrichissent le portrait ; en leur absence, les
sections concernées sont simplement marquées comme indisponibles.

Les domaines fonctionnels (HMA, topologie membranaire, site actif…) ne sont pas
un fichier local : l'API les récupère à la demande depuis l'EBI Proteins API.
La littérature (résumés PubMed) est récupérée de la même façon via NCBI
E-utilities, pour un variant à la fois.
