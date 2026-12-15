"""Algorithme de regroupement des candidats et résolution de VariantIdentity."""
from __future__ import annotations
from collections import defaultdict
from wilson_llm.config import ReferenceConfig
from wilson_llm.normalization.variant_identity import _VariantIdentityMixin
from wilson_llm.normalization.variant_types import (GenomicMatchKey, RawVariantCandidate, ResolutionResult, VariantResolutionError, _UnionFind, _genomic_match_keys)

class VariantResolver(_VariantIdentityMixin):
        def __init__(self, reference: ReferenceConfig) -> None:
            self._reference = reference
            self._candidates: list[RawVariantCandidate] = []

        def add_candidate(self, candidate: RawVariantCandidate) -> None:
            self._candidates.append(candidate)

        def resolve_all(self) -> ResolutionResult:
            n = len(self._candidates)
            uf = _UnionFind(n)

            resolvable_idx: list[int] = []
            unresolvable: list[RawVariantCandidate] = []
            for idx, c in enumerate(self._candidates):
                if c.clinvar_variation_id or _genomic_match_keys(c) or c.rsid:
                    resolvable_idx.append(idx)
                else:
                    unresolvable.append(c)

            # Niveau 1 : clinvar_variation_id
            by_variation_id: dict[str, list[int]] = defaultdict(list)
            for idx in resolvable_idx:
                vid = self._candidates[idx].clinvar_variation_id
                if vid:
                    by_variation_id[vid].append(idx)
            for indices in by_variation_id.values():
                for other in indices[1:]:
                    uf.union(indices[0], other)

            # Niveau 2 : clé(s) génomique(s) — SPDI et brut comme ALIAS
            by_genomic_key: dict[GenomicMatchKey, list[int]] = defaultdict(list)
            for idx in resolvable_idx:
                for key in _genomic_match_keys(self._candidates[idx]):
                    by_genomic_key[key].append(idx)
            for indices in by_genomic_key.values():
                for other in indices[1:]:
                    uf.union(indices[0], other)

            # Contrôle d'intégrité sur les groupes FORTS avant le niveau faible :
            # toute contradiction interne est fatale ici (contrôle d'intégrité
            # #1 décidé en revue d'architecture), jamais absorbée silencieusement.
            strong_groups: dict[int, list[int]] = defaultdict(list)
            for idx in resolvable_idx:
                strong_groups[uf.find(idx)].append(idx)
            for members in strong_groups.values():
                self._check_no_contradiction(members)

            # Agrégats PAR RACINE pour les contrôles de compatibilité du niveau
            # faible — c'est ce qui empêche le pont transitif.
            root_variation_ids: dict[int, set[str]] = defaultdict(set)
            root_raw_keys: dict[int, set[tuple]] = defaultdict(set)
            root_alleles: dict[int, set[tuple[str, str]]] = defaultdict(set)
            for idx in resolvable_idx:
                root = uf.find(idx)
                c = self._candidates[idx]
                if c.clinvar_variation_id:
                    root_variation_ids[root].add(c.clinvar_variation_id)
                if c.assembly and c.chrom and c.pos and c.ref and c.alt:
                    root_raw_keys[root].add((c.assembly, c.chrom, c.pos, c.ref, c.alt))
                if c.ref and c.alt:
                    root_alleles[root].add((c.ref, c.alt))

            def merge_root_data(survivor: int, absorbed: int) -> None:
                root_variation_ids[survivor] |= root_variation_ids.pop(absorbed, set())
                root_raw_keys[survivor] |= root_raw_keys.pop(absorbed, set())
                root_alleles[survivor] |= root_alleles.pop(absorbed, set())

            # Niveau 3 : rsID — fusion SEULEMENT si les GROUPES COMPLETS sont
            # compatibles, jamais juste la paire locale.
            by_rsid: dict[str, list[int]] = defaultdict(list)
            for idx in resolvable_idx:
                rsid = self._candidates[idx].rsid
                if rsid:
                    by_rsid[rsid].append(idx)

            guard_log: list[tuple[str, str]] = []
            for rsid, indices in by_rsid.items():
                base = indices[0]
                for other in indices[1:]:
                    ri, rj = uf.find(base), uf.find(other)
                    if ri == rj:
                        continue
                    vi, vj = root_variation_ids[ri], root_variation_ids[rj]
                    gi, gj = root_raw_keys[ri], root_raw_keys[rj]
                    ai, aj = root_alleles[ri], root_alleles[rj]
                    if vi and vj and vi.isdisjoint(vj):
                        guard_log.append((rsid, "variation_id contradictoire au niveau du groupe"))
                        continue
                    if gi and gj and gi.isdisjoint(gj):
                        guard_log.append((rsid, "coordonnées contradictoires au niveau du groupe"))
                        continue
                    if ai and aj and ai.isdisjoint(aj):
                        guard_log.append((rsid, "allèle contradictoire au niveau du groupe"))
                        continue
                    new_root = uf.union(ri, rj)
                    other_root = rj if new_root == ri else ri
                    merge_root_data(new_root, other_root)

            groups: dict[int, list[int]] = defaultdict(list)
            for idx in resolvable_idx:
                groups[uf.find(idx)].append(idx)

            identities = [
                self._build_identity([self._candidates[i] for i in members])
                for members in groups.values()
            ]

            return ResolutionResult(
                identities=identities, unresolvable=unresolvable, rsid_guard_log=guard_log
            )

        def _check_no_contradiction(self, member_indices: list[int]) -> None:
            members = [self._candidates[i] for i in member_indices]
            vids = {c.clinvar_variation_id for c in members if c.clinvar_variation_id}
            if len(vids) > 1:
                raise VariantResolutionError(
                    f"clinvar_variation_id contradictoires dans un groupe fort "
                    f"({[c.source_record_id for c in members]}) : {vids}"
                )
            raw_keys = {
                (c.assembly, c.chrom, c.pos, c.ref, c.alt)
                for c in members
                if c.assembly and c.chrom and c.pos and c.ref and c.alt
            }
            if len(raw_keys) > 1:
                raise VariantResolutionError(
                    f"Coordonnées génomiques brutes contradictoires dans un groupe fort "
                    f"({[c.source_record_id for c in members]}) : {raw_keys}"
                )
            spdis = {c.canonical_spdi for c in members if c.canonical_spdi}
            if len(spdis) > 1:
                raise VariantResolutionError(
                    f"canonical_spdi contradictoires dans un groupe fort "
                    f"({[c.source_record_id for c in members]}) : {spdis}"
                )
            allele_ids = {c.clinvar_allele_id for c in members if c.clinvar_allele_id}
            if len(allele_ids) > 1:
                raise VariantResolutionError(
                    f"clinvar_allele_id contradictoires dans un groupe fort "
                    f"({[c.source_record_id for c in members]}) : {allele_ids}"
                )

