"""Façade publique de normalisation des variants.

La logique est répartie entre variant_types, variant_resolver et
variant_identity afin de garder chaque responsabilité sous 300 lignes.
"""
from wilson_llm.normalization.variant_types import RawVariantCandidate, ResolutionResult, VariantResolutionError
from wilson_llm.normalization.variant_resolver import VariantResolver

__all__ = ["RawVariantCandidate", "ResolutionResult", "VariantResolutionError", "VariantResolver"]
