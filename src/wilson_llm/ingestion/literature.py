"""
src/wilson_llm/ingestion/literature.py

Récupère de VRAIS résumés PubMed via l'API NCBI E-utilities (efetch,
db=pubmed) -- pas un simple décompte de PMID (cf. UniProt), le contenu
réel de l'abstract.

VALIDÉ EN SESSION (fetch réel effectué, pas une supposition) :
  https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=11748933,11700088&retmode=xml
a retourné un XML PubmedArticleSet réel, dont le schéma exact (confirmé par
lecture directe de la réponse) est repris ci-dessous : PubmedArticleSet >
PubmedArticle > MedlineCitation > Article > ArticleTitle / Abstract >
AbstractText, AuthorList > Author > LastName, Journal > Title,
JournalIssue > PubDate > Year.

LIMITE HONNÊTE : ce module n'a PAS pu être exécuté dans mon environnement
(bash_tool n'a pas d'accès réseau, cf. configuration). Le parsing XML
ci-dessous est écrit contre le VRAI schéma observé via un fetch direct
(outil web_fetch, pas bash) sur un exemple de la documentation officielle
NCBI -- pas contre le schéma spécifique des PMID de ce projet, jamais
testés un par un. À vérifier réellement à la première exécution côté
utilisateur.

CONTENU RÉCUPÉRÉ : UNIQUEMENT l'abstract structuré (balise AbstractText).
JAMAIS le texte intégral -- PubMed/E-utilities ne le fournit pas, et ce
système ne prétend jamais avoir lu davantage que ce qui est réellement
récupéré (cf. LiteratureAbstract.content_type, toujours "abstract").

VOLUME : PAS conçu pour pré-charger tous les PMID de tous les variants au
démarrage (un seul variant peut porter jusqu'à 88 PMID réels, cf. session
-- multiplié par 66 variants, plusieurs milliers d'appels, impraticable et
contraire aux limites de taux NCBI ~3 req/s sans clé API). Conçu pour un
appel À LA DEMANDE, sur une liste de PMID déjà connue pour UN variant,
avec une limite explicite (cf. orchestration/tools.py,
fetch_literature_for_variant()) plutôt qu'une tentative de tout récupérer.

RATE LIMIT NCBI : ~3 requêtes/seconde sans clé API (documenté par NCBI).
Ce module respecte un délai minimal entre lots (_MIN_DELAY_SECONDS) --
n'a pas pu être vérifié en conditions réelles de charge, à surveiller.
"""

from __future__ import annotations

import time
import xml.etree.ElementTree as ET
from datetime import date
from urllib.parse import urlencode
from urllib.request import urlopen

from wilson_llm.domain import LiteratureAbstract

_EFETCH_BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
_BATCH_SIZE = 20            # nombre de PMID par requête -- raisonnable, jamais testé à l'échelle réelle
_MIN_DELAY_SECONDS = 0.4    # ~2.5 req/s, sous la limite NCBI de 3 req/s sans clé API


class LiteratureFetchError(RuntimeError):
    """Échec de récupération ou de parsing -- jamais absorbé silencieusement."""


def _parse_pubmed_xml(xml_text: str, retrieved_at: date) -> dict[str, LiteratureAbstract]:
    """
    Parse un PubmedArticleSet réel (schéma confirmé par fetch direct en
    session, cf. docstring du module). Un article sans AbstractText
    structuré donne abstract_text=None -- jamais une chaîne vide inventée.
    """
    root = ET.fromstring(xml_text)
    result: dict[str, LiteratureAbstract] = {}

    for article in root.findall(".//PubmedArticle"):
        pmid_el = article.find(".//PMID")
        if pmid_el is None or not pmid_el.text:
            continue
        pmid = pmid_el.text

        title_el = article.find(".//ArticleTitle")
        title = "".join(title_el.itertext()).strip() if title_el is not None else "(titre indisponible)"

        abstract_parts = [
            "".join(el.itertext()) for el in article.findall(".//Abstract/AbstractText")
        ]
        abstract_text = " ".join(p.strip() for p in abstract_parts if p.strip()) or None

        journal_el = article.find(".//Journal/Title")
        journal = journal_el.text if journal_el is not None else None

        year_el = article.find(".//JournalIssue/PubDate/Year")
        publication_year = int(year_el.text) if year_el is not None and year_el.text and year_el.text.isdigit() else None

        authors = article.findall(".//AuthorList/Author")
        first_author = None
        if authors:
            last_name = authors[0].find("LastName")
            first_author = last_name.text if last_name is not None else None

        result[pmid] = LiteratureAbstract(
            pmid=pmid,
            title=title,
            abstract_text=abstract_text,
            journal=journal,
            publication_year=publication_year,
            first_author=first_author,
            author_count=len(authors),
            retrieved_at=retrieved_at,
        )

    return result


def fetch_pubmed_abstracts(pmids: list[str]) -> dict[str, LiteratureAbstract]:
    """
    Récupère les abstracts pour une liste de PMID, par lots de
    _BATCH_SIZE, avec un délai minimal entre lots (cf. docstring du
    module). PMID introuvables ou sans abstract structuré : absents du
    dict retourné ou avec abstract_text=None -- jamais une exception pour
    un PMID individuel manquant (peut arriver, un article retiré ou trop
    ancien pour avoir un abstract structuré).

    NON TESTÉ EN CONDITIONS RÉELLES DE CHARGE (plusieurs lots, vrai volume)
    -- cf. limite honnête en tête de module.
    """
    if not pmids:
        return {}

    result: dict[str, LiteratureAbstract] = {}
    retrieved_at = date.today()

    for i in range(0, len(pmids), _BATCH_SIZE):
        batch = pmids[i:i + _BATCH_SIZE]
        params = {"db": "pubmed", "id": ",".join(batch), "retmode": "xml"}
        url = f"{_EFETCH_BASE_URL}?{urlencode(params)}"

        try:
            with urlopen(url, timeout=30) as response:
                xml_text = response.read().decode("utf-8")
        except Exception as e:
            raise LiteratureFetchError(
                f"Échec de récupération PubMed pour le lot {batch} : {e}"
            ) from e

        try:
            batch_result = _parse_pubmed_xml(xml_text, retrieved_at)
        except ET.ParseError as e:
            raise LiteratureFetchError(
                f"Réponse NCBI illisible (XML invalide) pour le lot {batch} : {e}"
            ) from e

        result.update(batch_result)

        if i + _BATCH_SIZE < len(pmids):
            time.sleep(_MIN_DELAY_SECONDS)

    return result