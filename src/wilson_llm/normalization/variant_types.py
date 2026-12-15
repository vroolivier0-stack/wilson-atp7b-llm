"""Contrats et primitives internes pour la résolution des variants ATP7B."""
from __future__ import annotations
from collections import Counter
from typing import NamedTuple, Optional
from pydantic import BaseModel, Field
from wilson_llm.domain import VariantIdentity

GenomicMatchKey = tuple

class VariantResolutionError(RuntimeError):
    """
    Levée quand des candidats regroupés via un identifiant FORT se
    contredisent sur des champs qui ne devraient jamais diverger au sein
    d'un même variant (coordonnées génomiques brutes, clinvar_variation_id,
    clinvar_allele_id). Signal qu'une hypothèse de jointure a été violée par
    les données réelles — à examiner, jamais à absorber silencieusement.
    """

class RawVariantCandidate(BaseModel):
    """
    Représentation minimale d'un enregistrement source, TELLE QUE INGESTION
    DOIT LA PRODUIRE. Ni parsing de fichier ni jointure ici : contrat
    d'entrée de la normalisation, distinct d'EvidenceItem (domain/evidence_models.py).
    """
    source: str = Field(min_length=1)
    source_record_id: str = Field(min_length=1)

    clinvar_variation_id: Optional[str] = None
    clinvar_allele_id: Optional[str] = None
    rsid: Optional[str] = None

    assembly: Optional[str] = None
    chrom: Optional[str] = None
    pos: Optional[int] = Field(default=None, gt=0)
    ref: Optional[str] = None
    alt: Optional[str] = None
    canonical_spdi: Optional[str] = None

    transcript_id: Optional[str] = None
    transcript_version: Optional[str] = None
    hgvs_c: Optional[str] = None

    uniprot_accession: Optional[str] = None   # si absent, ReferenceConfig fait foi (cf. VariantResolver)
    hgvs_p: Optional[str] = None
    # Pas de borne supérieure ici : dépend de ReferenceConfig.canonical_protein_length,
    # pas d'une constante codée en dur dans ce module (même principe que pour uniprot_accession).
    protein_position: Optional[int] = Field(default=None, ge=1)
    ref_aa: Optional[str] = None
    alt_aa: Optional[str] = None

class ResolutionResult(NamedTuple):
    identities: list[VariantIdentity]
    unresolvable: list[RawVariantCandidate]
    rsid_guard_log: list[tuple[str, str]]  # (rsid, raison du blocage) — visibilité, pas juste silence

def _genomic_match_keys(c: RawVariantCandidate) -> list[GenomicMatchKey]:
    """
    Un candidat peut contribuer à PLUSIEURS clés (SPDI ET coordonnées
    brutes) traitées comme des ALIAS du même variant — pas une alternative
    exclusive. C'est ce qui permet à un ClinVar (SPDI+brut) de matcher un
    gnomAD (brut seul) via leur clé brute commune.
    """
    keys: list[GenomicMatchKey] = []
    if c.canonical_spdi:
        keys.append(("spdi", c.canonical_spdi))
    if c.assembly and c.chrom and c.pos and c.ref and c.alt:
        keys.append(("raw", c.assembly, c.chrom, c.pos, c.ref, c.alt))
    return keys

def _max_shared_count(values: list) -> int:
    counts = Counter(v for v in values if v is not None)
    return max(counts.values(), default=0)

class _UnionFind:
    def __init__(self, n: int) -> None:
        self._parent = list(range(n))

    def find(self, i: int) -> int:
        while self._parent[i] != i:
            self._parent[i] = self._parent[self._parent[i]]
            i = self._parent[i]
        return i

    def union(self, i: int, j: int) -> int:
        ri, rj = self.find(i), self.find(j)
        if ri != rj:
            self._parent[rj] = ri
        return self.find(i)
