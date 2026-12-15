"""Assemble position-based residue context."""

from __future__ import annotations

from wilson_llm.domain import AlphafoldStructural, ConsurfEvidence, ResidueContext, VariantIdentity

_THREE_TO_ONE_LETTER_AA = {'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C', 'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I', 'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P', 'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V'}

def _three_to_one_letter(aa: str) -> str | None:
    """Retourne None si le code n'est pas reconnu -- jamais une valeur inventée."""
    return _THREE_TO_ONE_LETTER_AA.get(aa)

def build_residue_context(uniprot_accession: str, position: int, ref_aa: str, consurf_by_position: dict[int, ConsurfEvidence], alphafold_by_position: dict[int, AlphafoldStructural], electrostatic_by_position: dict[int, float] | None=None) -> ResidueContext | None:
    """
    Assemble un ResidueContext pour une position donnée -- jointure PAR
    POSITION (pas par variant), cf. ingestion/consurf.py et
    ingestion/structure.py. Retourne None si aucune des trois sources ne
    couvre cette position (jamais un objet vide silencieux).
    """
    consurf = consurf_by_position.get(position)
    alphafold = alphafold_by_position.get(position)
    electrostatic = (electrostatic_by_position or {}).get(position)
    if consurf is None and alphafold is None and (electrostatic is None):
        return None
    return ResidueContext(uniprot_accession=uniprot_accession, position=position, ref_aa=ref_aa, uniprot_annotations=[], consurf=consurf, alphafold=alphafold, electrostatic_potential_kt_e=electrostatic)

def build_residue_context_for_corpus(identities: list[VariantIdentity], uniprot_accession: str, consurf_by_position: dict[int, ConsurfEvidence], alphafold_by_position: dict[int, AlphafoldStructural], electrostatic_by_position: dict[int, float] | None=None) -> dict[str, ResidueContext]:
    """
    Construit un ResidueContext par identité porteuse d'un
    clinvar_variation_id, d'une position ET d'un ref_aa convertible en 1
    lettre -- une seule fois pour tout le corpus, même principe que
    build_evidence_for_corpus() (coûteux une fois, pas par requête).

    Identités ignorées silencieusement si position/ref_aa absents ou code
    acide aminé non reconnu (jamais une exception qui casserait
    build_pipeline_state(), jamais une valeur devinée).

    Retourne {clinvar_variation_id: ResidueContext}.
    """
    result: dict[str, ResidueContext] = {}
    for identity in identities:
        vid = identity.external_ids.clinvar_variation_id
        if not vid:
            continue
        position = next((a.position for a in identity.protein_consequence_annotations if a.position), None)
        ref_aa_three_letter = next((a.ref_aa for a in identity.protein_consequence_annotations if a.ref_aa), None)
        if position is None or ref_aa_three_letter is None:
            continue
        ref_aa = _three_to_one_letter(ref_aa_three_letter)
        if ref_aa is None:
            continue
        context = build_residue_context(uniprot_accession, position, ref_aa, consurf_by_position, alphafold_by_position, electrostatic_by_position=electrostatic_by_position)
        if context is not None:
            result[vid] = context
    return result
