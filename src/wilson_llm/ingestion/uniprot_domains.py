"""Récupération des domaines fonctionnels UniProt et conversion en annotations."""
from __future__ import annotations

import json
from urllib.request import Request, urlopen

from wilson_llm.domain import UniprotFeatureAnnotation

_PROTEINS_API_FEATURES_URL = "https://www.ebi.ac.uk/proteins/api/features/{accession}"
# Point d'accès principal de la même API : même schéma de features, utilisé
# en secours quand le premier répond par une erreur passagère (503 observé).
_PROTEINS_API_ENTRY_URL = "https://www.ebi.ac.uk/proteins/api/proteins/{accession}"

# Types de features UniProt considérés comme "fonctionnels" pour le
# portrait -- exclut délibérément des types purement structuraux déjà
# couverts par AlphaFold/ConSurf (ex. "HELIX", "STRAND", "TURN").
_FUNCTIONAL_FEATURE_TYPES = {
    "DOMAIN", "REGION", "TOPO_DOM", "TRANSMEM", "ACT_SITE",
    "BINDING", "METAL", "MOTIF", "SITE",
}

class UniprotDomainFetchError(RuntimeError):
    """Échec de récupération ou de parsing des domaines -- jamais absorbé silencieusement."""

def fetch_uniprot_domains(accession: str) -> list[dict]:
    """
    Récupère les features UniProtKB (domaines, régions, sites...) pour
    l'accession donnée, via l'EBI Proteins API. Retourne la liste brute de
    features JSON telles que reçues -- transformation vers
    UniprotFeatureAnnotation faite séparément par build_feature_annotations().
    Schéma de réponse documenté dans ingestion/uniprot.py.
    """
    errors = []
    data = None
    for template in (_PROTEINS_API_FEATURES_URL, _PROTEINS_API_ENTRY_URL):
        request = Request(template.format(accession=accession), headers={"Accept": "application/json"})
        try:
            with urlopen(request, timeout=30) as response:
                data = json.loads(response.read().decode("utf-8"))
            break
        except (OSError, ValueError) as e:  # erreurs réseau/HTTP (OSError) ou JSON invalide (ValueError)
            errors.append(f"{request.full_url} : {e}")
    if data is None:
        raise UniprotDomainFetchError(
            f"Échec de récupération des domaines UniProt pour {accession} : " + " ; ".join(errors)
        )

    features = data.get("features")
    if features is None:
        raise UniprotDomainFetchError(
            f"Réponse inattendue de l'EBI Proteins API pour {accession} -- "
            f"clé 'features' absente. Schéma probablement différent de celui "
            f"documenté dans ingestion/uniprot.py."
        )
    return features

def build_feature_annotations(raw_features: list[dict]) -> list[UniprotFeatureAnnotation]:
    """
    Convertit les features brutes EBI Proteins API en UniprotFeatureAnnotation,
    filtrées aux types fonctionnels pertinents (_FUNCTIONAL_FEATURE_TYPES).

    SCHÉMA CONFIRMÉ (vraie réponse obtenue et inspectée pour
    P35670, plus plusieurs recherches infructueuses) : begin/end sont des
    champs STRING DIRECTS sur l'objet feature (ex. {"type": "DOMAIN",
    "begin": "58", "end": "124"}), PAS imbriqués sous "location" comme
    supposé initialement (cette première version aurait retourné 0 domaine
    pour TOUTE réponse réelle, silencieusement -- jamais exécutée en
    production, corrigée avant tout déploiement).

    Vérifié sur les 6 domaines HMA (copper-binding), la topologie
    complète (8 hélices transmembranaires), les 2 régions désordonnées,
    le site actif (position 1027, résidu catalytique
    4-aspartylphosphate) et les sites de liaison Cu(+)/Mg(2+) réels de
    P35670 -- recoupés avec nos 72 positions réelles : 6/72 tombent dans
    un domaine/site fonctionnel (dont VariationID 660018 exactement sur
    le résidu catalytique).

    "begin"/"end" peuvent valoir "~" pour certaines features (ex. CHAIN
    "WND/140 kDa", clivage protéolytique de position N-terminale
    inconnue) -- non numérique, exclu par le try/except ci-dessous,
    jamais une position devinée.

    Pour BINDING, le nom est enrichi avec le ligand réel (Cu(+), Mg(2+))
    quand présent -- information directement utile pour un transporteur
    de cuivre, jamais inventée (lue depuis feat["ligand"]["name"]).
    """
    result: list[UniprotFeatureAnnotation] = []
    for feat in raw_features:
        feature_type = feat.get("type")
        if feature_type not in _FUNCTIONAL_FEATURE_TYPES:
            continue

        begin = feat.get("begin")
        end = feat.get("end")
        if begin is None or end is None:
            continue

        description = feat.get("description") or None
        name = description or feature_type
        ligand = feat.get("ligand")
        if ligand and ligand.get("name"):
            name = f"{name} ({ligand['name']})" if description else f"{feature_type} ({ligand['name']})"

        try:
            result.append(UniprotFeatureAnnotation(
                feature_type=feature_type,
                name=name,
                begin=int(begin),
                end=int(end),
                description=description,
            ))
        except (ValueError, TypeError):
            continue  # begin/end non numérique (ex. "~") -- ignorée, jamais devinée

    return result

