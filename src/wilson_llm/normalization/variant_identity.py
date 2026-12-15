"""Construction et qualification d'une VariantIdentity résolue."""
from __future__ import annotations
from collections import Counter
from typing import Optional
from wilson_llm.domain import (ConsistencyStatus, ExternalIds, GenomicKey, ProteinConsequenceAnnotation, ResolutionStatus, TranscriptAnnotation, VariantIdentity)
from wilson_llm.normalization.variant_types import RawVariantCandidate, VariantResolutionError, _genomic_match_keys, _max_shared_count

class _VariantIdentityMixin:
        def _build_identity(self, group: list[RawVariantCandidate]) -> VariantIdentity:
            genomic_key = self._pick_genomic_key(group)
            if genomic_key is None:
                raise VariantResolutionError(
                    f"Groupe résolu {[c.source_record_id for c in group]} sans aucune "
                    "coordonnée génomique brute exploitable — impossible de construire "
                    "une GenomicKey valide (champ obligatoire, contrat figé)."
                )

            external_ids = self._merge_external_ids(group)

            transcript_annotations = [
                TranscriptAnnotation(
                    transcript_id=c.transcript_id,
                    version=c.transcript_version,
                    hgvs_c=c.hgvs_c,
                    source=c.source,
                )
                for c in group
                if c.transcript_id
            ]

            # Défaut sur ReferenceConfig.uniprot_accession si le candidat ne
            # renseigne pas explicitement l'accession -- évite de perdre
            # l'annotation protéique d'un candidat qui ne recopie pas P35670
            # ligne par ligne.
            protein_annotations = [
                ProteinConsequenceAnnotation(
                    uniprot_accession=c.uniprot_accession or self._reference.uniprot_accession,
                    hgvs_p=c.hgvs_p,
                    position=c.protein_position,
                    ref_aa=c.ref_aa,
                    alt_aa=c.alt_aa,
                    source=c.source,
                )
                for c in group
                if c.uniprot_accession or c.hgvs_p or c.protein_position or (c.ref_aa and c.alt_aa)
            ]

            return VariantIdentity(
                genomic_key=genomic_key,
                external_ids=external_ids,
                transcript_annotations=transcript_annotations,
                protein_consequence_annotations=protein_annotations,
                resolution_status=self._determine_resolution_status(group),
                cross_annotation_consistency=self._determine_consistency(protein_annotations),
            )

        def _pick_genomic_key(self, group: list[RawVariantCandidate]) -> Optional[GenomicKey]:
            raw_keys = {
                (c.assembly, c.chrom, c.pos, c.ref, c.alt)
                for c in group
                if c.assembly and c.chrom and c.pos and c.ref and c.alt
            }
            if not raw_keys:
                return None
            # Contradiction déjà interceptée par _check_no_contradiction pour les
            # groupes forts ; re-vérifié ici par défense en profondeur (ce
            # champion peut aussi être appelé isolément dans des tests).
            if len(raw_keys) > 1:
                raise VariantResolutionError(
                    f"Coordonnées génomiques brutes contradictoires "
                    f"({[c.source_record_id for c in group]}) : {raw_keys}"
                )
            assembly, chrom, pos, ref, alt = next(iter(raw_keys))
            canonical_spdi = next((c.canonical_spdi for c in group if c.canonical_spdi), None)
            return GenomicKey(
                assembly=assembly, chrom=chrom, pos=pos, ref=ref, alt=alt,
                canonical_spdi=canonical_spdi,
            )

        def _merge_external_ids(self, group: list[RawVariantCandidate]) -> ExternalIds:
            variation_ids = {c.clinvar_variation_id for c in group if c.clinvar_variation_id}
            allele_ids = {c.clinvar_allele_id for c in group if c.clinvar_allele_id}
            rsids = {c.rsid for c in group if c.rsid}
            # Contradictions déjà interceptées en amont pour les groupes forts ;
            # re-vérifié ici par défense en profondeur.
            if len(variation_ids) > 1:
                raise VariantResolutionError(f"Plusieurs clinvar_variation_id distincts : {variation_ids}")
            if len(allele_ids) > 1:
                raise VariantResolutionError(f"Plusieurs clinvar_allele_id distincts : {allele_ids}")
            if len(rsids) > 1:
                raise VariantResolutionError(f"Plusieurs rsid distincts : {rsids}")
            return ExternalIds(
                clinvar_variation_id=next(iter(variation_ids), None),
                clinvar_allele_id=next(iter(allele_ids), None),
                rsid=next(iter(rsids), None),
            )

        def _determine_resolution_status(self, group: list[RawVariantCandidate]) -> ResolutionStatus:
            """
            Meilleure BASE DE RÉSOLUTION disponible (cf. docstring du module) —
            pas nécessairement une corroboration inter-source.
            """
            variation_ids = [c.clinvar_variation_id for c in group]
            if _max_shared_count(variation_ids) >= 2 or (
                len(group) == 1 and group[0].clinvar_variation_id
            ):
                return ResolutionStatus.EXACT_ID_MATCH

            key_counts = Counter(k for c in group for k in _genomic_match_keys(c))
            has_own_key = bool(_genomic_match_keys(group[0])) if len(group) == 1 else False
            if (key_counts and max(key_counts.values()) >= 2) or (len(group) == 1 and has_own_key):
                return ResolutionStatus.GENOMIC_MATCH

            rsids = [c.rsid for c in group]
            if _max_shared_count(rsids) >= 2 or (len(group) == 1 and group[0].rsid):
                return ResolutionStatus.RSID_ONLY

            # Défensif : ne devrait pas être atteint (groupe déjà filtré par resolvable_idx).
            return ResolutionStatus.UNMATCHED

        def _determine_consistency(
            self, protein_annotations: list[ProteinConsequenceAnnotation]
        ) -> ConsistencyStatus:
            """
            Politique CONSERVATRICE (corrigée en revue — la version précédente
            pouvait déclarer CONSISTENT à partir d'une seule annotation, ce qui
            ne prouve rien sur une concordance) :

                < 2 annotations comparables entre elles       -> UNVERIFIED
                >= 2 triplets (position, ref_aa, alt_aa) complets :
                    identiques   -> CONSISTENT
                    différents   -> CONFLICTING
                cas MIXTE (au moins un triplet complet ET au moins une autre
                annotation qui n'a QUE hgvs_p, donc non comparable au triplet
                sans parser le HGVS, ce que ce module ne fait pas) -> UNVERIFIED,
                JAMAIS une fausse concordance simplement parce qu'un triplet
                existe par ailleurs.
                Sinon (0 ou 1 hgvs_p exploitable, pas de triplet) -> UNVERIFIED.
            """
            with_triplet = [
                a for a in protein_annotations
                if a.position is not None and a.ref_aa and a.alt_aa
            ]
            with_triplet_ids = {id(a) for a in with_triplet}
            hgvsp_only = [
                a for a in protein_annotations
                if id(a) not in with_triplet_ids and a.hgvs_p
            ]

            if with_triplet and hgvsp_only:
                return ConsistencyStatus.UNVERIFIED

            if len(with_triplet) >= 2:
                triplets = {(a.position, a.ref_aa, a.alt_aa) for a in with_triplet}
                return (
                    ConsistencyStatus.CONFLICTING if len(triplets) > 1
                    else ConsistencyStatus.CONSISTENT
                )

            hgvs_p_annotations = [a for a in protein_annotations if a.hgvs_p]
            if len(hgvs_p_annotations) >= 2:
                hgvs_ps = {a.hgvs_p for a in hgvs_p_annotations}
                return (
                    ConsistencyStatus.CONFLICTING if len(hgvs_ps) > 1
                    else ConsistencyStatus.CONSISTENT
                )

            return ConsistencyStatus.UNVERIFIED

