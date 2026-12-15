"""
src/wilson_llm/ingestion/uniprot.py

Parse le JSON UniProt "variation" (atp7b_variants_annotation.json.json,
2627 features de type VARIANT pour P35670) vers UniprotCuratedVariant.

DÉCOUVERTE IMPORTANTE (session) : ce fichier ne contient AUCUNE feature de
type "Domain"/"Region"/"Topological domain"/"Site" -- uniquement des
VARIANT. Le nom du dossier ("Fonction biologique_domaines") est trompeur :
ce fichier n'alimente PAS UniprotFeatureAnnotation (domaines/régions,
toujours vide faute de source), mais UniprotCuratedVariant ET, de façon
inattendue, une vraie source de LITTÉRATURE -- chaque variant porte ses
propres références PubMed (champ "association[].evidences[].source").

CORRECTIF CRITIQUE (session, découvert lors du test d'intégration final) :
la jointure PAR SEUL rsID était BUGUÉE. Un même rsID peut être partagé par
PLUSIEURS features UniProt représentant des SUBSTITUTIONS DIFFÉRENTES à la
même position (site multi-allélique, même piège que celui déjà connu et
défendu côté ClinVar/gnomAD -- cf. normalization/variants.py, garde-fou
rsID -- mais jamais appliqué ici jusqu'à cette correction).

Vérifié sur données réelles : 25/60 (42%) de nos variants curés porteurs
d'un rsID sont concernés par cette collision. Exemple concret :
rs1394999756 pointe vers DEUX features UniProt distinctes -- Gly711Arg
(g.51958535C>T) ET Gly711Trp (g.51958535C>A). Sans désambiguïsation, le
dict {rsid: feature} gardait silencieusement la DERNIÈRE rencontrée,
potentiellement la MAUVAISE pour la moitié de nos variants concernés.

CORRECTIF : load_uniprot_variants_by_rsid() retourne désormais TOUTES les
features par rsID (list, pas une seule), et la désambiguïsation se fait en
comparant le champ "genomicLocation" de chaque candidate (ex.
"NC_000013.11:g.51958535C>A") aux coordonnées génomiques DÉJÀ CONNUES de
l'identité résolue (identity.genomic_key.pos/ref/alt, cf.
evidence/builder.py, build_evidence_for_corpus()) -- la même clé
génomique canonique utilisée partout ailleurs dans le projet pour ce type
de désambiguïsation, jamais une nouvelle règle inventée.

wildType/mutatedType : manquants sur 248/1412 features UniProt possédant un
dbSNP xref (17.6%, sur l'ENSEMBLE du fichier -- 0/72 sur nos variants curés
spécifiquement, vérifié). Gérés en les rendant optionnels ici plutôt que de
supposer leur présence garantie.

INDEPENDENCE_STATUS : chaque UniprotCuratedVariant est marqué
CROSS_REFERENCED, jamais INDEPENDENT -- ces entrées citent explicitement
ClinVar/ClinGen/dbSNP dans leurs propres xrefs, elles ne constituent pas une
seconde source indépendante de notre ClinVarEvidence, malgré la richesse de
l'information (PubMed, fréquences). Simplification assumée : sourceType
("large_scale_study"/"mixed"/"uniprot") pourrait permettre une distinction
plus fine à l'avenir, non exploitée ici (0% de brodage -- pas de nuance
inventée sans règle claire).

CE QUI N'EST PAS FAIT ICI :
- Aucune récupération du contenu des articles PubMed (juste les PMID,
  utilisables comme graine pour une future branche littérature/RAG,
  ingestion/literature.py, toujours vide).
- populationFrequencies (présent dans le JSON, ex. MAF ClinVar) non extrait
  ici -- déjà couvert par gnomAD/ClinVar directement, éviter la redondance
  sans règle de fusion établie.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from wilson_llm.domain import IndependenceStatus, UniprotCuratedVariant, UniprotFeatureAnnotation

_INDEPENDENCE_SOURCE_NOTE = (
    "UniProt agrège des xrefs ClinVar/ClinGen/dbSNP -- pas une source "
    "indépendante de ClinVar pour la classification, malgré la richesse "
    "des références PubMed associées."
)

_GENOMIC_LOCATION_PATTERN = re.compile(r"g\.(?P<pos>\d+)(?P<ref>[ACGT]+)>(?P<alt>[ACGT]+)")


class UniprotParsingError(RuntimeError):
    """Structure de fichier UniProt inattendue -- jamais absorbée silencieusement."""


def load_uniprot_variants_by_rsid(path: Path) -> dict[str, list[dict]]:
    """
    Retourne {rsID: [feature_brute, ...]} -- TOUTES les features partageant
    ce rsID, PAS une seule (cf. correctif dans le docstring du module : un
    rsID peut être multi-allélique). La désambiguïsation par coordonnées
    génomiques exactes se fait à l'appel (build_evidence_for_corpus()),
    qui seul connaît les coordonnées de l'identité à joindre.
    """
    with path.open(encoding="utf-8") as f:
        data = json.load(f)

    if "features" not in data:
        raise UniprotParsingError(f"{path} : clé 'features' absente -- format JSON inattendu.")

    by_rsid: dict[str, list[dict]] = {}
    for feature in data["features"]:
        if feature.get("type") != "VARIANT":
            continue
        for xref in feature.get("xrefs", []):
            if xref.get("name") == "dbSNP" and xref.get("id"):
                by_rsid.setdefault(xref["id"], []).append(feature)

    if not by_rsid:
        raise UniprotParsingError(f"{path} : aucune feature VARIANT avec xref dbSNP trouvée.")

    return by_rsid


def _parse_genomic_location(feature: dict) -> tuple[int, str, str] | None:
    """
    Extrait (pos, ref, alt) du champ genomicLocation UniProt (ex.
    "NC_000013.11:g.51958535C>A" -> (51958535, "C", "A")). Retourne None si
    absent ou format inattendu -- jamais une valeur devinée.
    """
    locations = feature.get("genomicLocation")
    if not locations:
        return None
    match = _GENOMIC_LOCATION_PATTERN.search(locations[0])
    if not match:
        return None
    return int(match.group("pos")), match.group("ref"), match.group("alt")


def select_uniprot_feature(
    candidates: list[dict], pos: int, ref: str, alt: str
) -> dict | None:
    """
    Désambiguïse entre plusieurs features UniProt partageant un même rsID,
    par correspondance EXACTE (position, ref, alt) avec les coordonnées
    génomiques déjà connues de l'identité (identity.genomic_key). Retourne
    None si aucune candidate ne correspond exactement, ou si plusieurs
    correspondent de façon ambiguë (ne devrait pas arriver -- signalerait
    une incohérence plus profonde, jamais résolue en devinant) -- jamais un
    choix arbitraire type "le premier" ou "le dernier".
    """
    if len(candidates) == 1:
        # Pas de collision réelle -- vérifie quand même la cohérence si
        # l'information est disponible, sans bloquer si elle est absente.
        loc = _parse_genomic_location(candidates[0])
        if loc is not None and loc != (pos, ref, alt):
            return None
        return candidates[0]

    matches = [c for c in candidates if _parse_genomic_location(c) == (pos, ref, alt)]
    if len(matches) == 1:
        return matches[0]
    return None  # 0 ou plusieurs correspondances exactes -- jamais un choix arbitraire


_EXPERIMENTAL_EVIDENCE_CODE = "ECO:0000269"  # "Experimental evidence" -- Evidence & Conclusion Ontology, confirmé via documentation UniProt/GOA (session)


def _extract_pubmed_refs(feature: dict) -> tuple[list[str], list[str]]:
    """
    Retourne (tous les PMID, sous-ensemble marqué preuve expérimentale
    ECO:0000269) -- distinction vérifiée sur les 66 variants réels du
    corpus curé : seulement 2 codes ECO rencontrés (ECO:0000269 et
    ECO:0000313 "imported information"), jamais devinée.
    """
    all_pmids: set[str] = set()
    experimental_pmids: set[str] = set()
    for association in feature.get("association", []):
        for evidence in association.get("evidences", []):
            source = evidence.get("source", {})
            if source.get("name") == "pubmed" and source.get("id"):
                pmid = source["id"]
                all_pmids.add(pmid)
                if evidence.get("code") == _EXPERIMENTAL_EVIDENCE_CODE:
                    experimental_pmids.add(pmid)
    return sorted(all_pmids), sorted(experimental_pmids)


def build_uniprot_curated_variant(feature: dict) -> UniprotCuratedVariant | None:
    """
    Construit un UniprotCuratedVariant à partir d'une feature brute.
    Retourne None si wildType/mutatedType manquent (17.6% du fichier
    complet, 0% de notre corpus curé réel, mais jamais supposé garanti) --
    jamais une valeur inventée pour combler le vide.
    """
    wild_type = feature.get("wildType")
    mutated_type = feature.get("mutatedType")
    if not wild_type or not mutated_type:
        return None

    xrefs: dict[str, list[str]] = {}
    for xref in feature.get("xrefs", []):
        name, xref_id = xref.get("name"), xref.get("id")
        if name and xref_id:
            xrefs.setdefault(name, []).append(xref_id)

    all_pmids, experimental_pmids = _extract_pubmed_refs(feature)
    return UniprotCuratedVariant(
        wild_type=wild_type,
        mutated_type=mutated_type,
        xrefs=xrefs,
        pubmed_refs=all_pmids,
        pubmed_refs_experimental=experimental_pmids,
        independence_status=IndependenceStatus.CROSS_REFERENCED,
        independence_source=_INDEPENDENCE_SOURCE_NOTE,
    )


# ---------------------------------------------------------------------------
# Domaines/régions fonctionnelles -- EBI Proteins API (SOURCE DIFFÉRENTE du
# JSON "Variation" utilisé ci-dessus)
# ---------------------------------------------------------------------------
#
# Le fichier "atp7b_variants_annotation.json.json" du projet ne contient
# QUE des features VARIANT (confirmé en session, cf. docstring en tête de
# module) -- aucune annotation de domaine/région n'y existe. Cette section
# récupère cette information depuis une AUTRE source officielle : l'EBI
# Proteins API (www.ebi.ac.uk/proteins/api), qui expose les features
# UniProtKB (Domain/Region/Site/Binding site/etc.) séparément des variants.
#
# CONFIRMÉ EN SESSION -- vraie réponse obtenue et inspectée pour P35670
# (endpoint /proteins/api/features/P35670, format JSON, Accept:application/json).
# Contenu réel confirmé : 6 domaines HMA (copper-binding, positions 58-124,
# 143-209, 257-323, 359-425, 488-554, 564-630), 8 hélices transmembranaires
# avec topologie complète, 2 régions désordonnées (230-249, 322-355), le
# site actif catalytique (position 1027, "4-aspartylphosphate intermediate"),
# 6 sites de liaison Cu(+) (paires de résidus par site : 69/72, 154/157,
# 268/271, 370/373, 499/502, 575/578) et un site Mg(2+) (1267, 1271) --
# exactement les "six copper binding sites and one active site" que la
# publication décrivant cette API (Nightingale et al. 2017, PMC5570157)
# annonçait sans en donner les positions précises.
#
# Recoupé avec nos 72 positions réelles : 6/72 variants tombent dans un
# domaine/site fonctionnel (dont VariationID 660018, position 1027, qui
# touche EXACTEMENT le résidu catalytique).
#
# SCHÉMA RÉEL CONFIRMÉ (différent d'une première version corrigée cette
# session) : begin/end sont des champs STRING DIRECTS sur l'objet feature
# (ex. {"type":"DOMAIN","begin":"58","end":"124"}), jamais imbriqués sous
# une clé "location". Voir build_feature_annotations() ci-dessous pour le
# détail complet du schéma et des cas limites (ex. begin="~" pour un
# clivage protéolytique de position N-terminale inconnue).


_PROTEINS_API_FEATURES_URL = "https://www.ebi.ac.uk/proteins/api/features/{accession}"

# Types de features UniProt considérés comme "fonctionnels" pour le
# portrait -- exclut délibérément des types purement structuraux déjà
# couverts par AlphaFold/ConSurf (ex. "HELIX", "STRAND", "TURN").
_FUNCTIONAL_FEATURE_TYPES = {
    "DOMAIN", "REGION", "TOPO_DOM", "TRANSMEM", "ACT_SITE",
    "BINDING", "METAL", "MOTIF", "SITE",
}

from wilson_llm.ingestion.uniprot_domains import UniprotDomainFetchError, build_feature_annotations, fetch_uniprot_domains
