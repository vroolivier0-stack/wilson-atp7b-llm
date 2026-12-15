"""Reference-table physicochemical properties and substitution calculations."""

from __future__ import annotations

from wilson_llm.domain import AminoAcidProperties, PhysicochemicalChange

# Histidine : chaîne latérale basique (pKa ~6), majoritairement NEUTRE à pH
# physiologique -- charge 0 et classe « basique (faiblement chargé) », pour
# que charge et polarité ne se contredisent jamais à l'affichage.
_AA_DATA: dict[str, tuple] = {'A': ('Ala', 89.0, 0.0, 8.1, 31.0, 1.8, 0, 'apolaire', False), 'R': ('Arg', 174.0, 0.65, 10.5, 124.0, -4.5, 1, 'chargé positif', False), 'N': ('Asn', 132.0, 1.33, 11.6, 56.0, -3.5, 0, 'polaire non chargé', False), 'D': ('Asp', 133.0, 1.38, 13.0, 54.0, -3.5, -1, 'chargé négatif', False), 'C': ('Cys', 121.0, 2.75, 5.5, 55.0, 2.5, 0, 'polaire non chargé', False), 'Q': ('Gln', 146.0, 0.89, 10.5, 85.0, -3.5, 0, 'polaire non chargé', False), 'E': ('Glu', 147.0, 0.92, 12.3, 83.0, -3.5, -1, 'chargé négatif', False), 'G': ('Gly', 75.0, 0.74, 9.0, 3.0, -0.4, 0, 'apolaire', False), 'H': ('His', 155.0, 0.58, 10.4, 96.0, -3.2, 0, 'basique (faiblement chargé)', False), 'I': ('Ile', 131.0, 0.0, 5.2, 111.0, 4.5, 0, 'apolaire', False), 'L': ('Leu', 131.0, 0.0, 4.9, 111.0, 3.8, 0, 'apolaire', False), 'K': ('Lys', 146.0, 0.33, 11.3, 119.0, -3.9, 1, 'chargé positif', False), 'M': ('Met', 149.0, 0.0, 5.7, 105.0, 1.9, 0, 'apolaire', False), 'F': ('Phe', 165.0, 0.0, 5.2, 132.0, 2.8, 0, 'apolaire', True), 'P': ('Pro', 115.0, 0.39, 8.0, 32.5, -1.6, 0, 'apolaire', False), 'S': ('Ser', 105.0, 1.42, 9.2, 32.0, -0.8, 0, 'polaire non chargé', False), 'T': ('Thr', 119.0, 0.71, 8.6, 61.0, -0.7, 0, 'polaire non chargé', False), 'W': ('Trp', 204.0, 0.13, 5.4, 170.0, -0.9, 0, 'apolaire', True), 'Y': ('Tyr', 181.19, 0.2, 6.2, 136.0, -1.3, 0, 'polaire non chargé', True), 'V': ('Val', 117.15, 0.0, 5.9, 84.0, 4.2, 0, 'apolaire', False)}

_GRANTHAM_ALPHA, _GRANTHAM_BETA, _GRANTHAM_GAMMA, _GRANTHAM_RHO = (1.833, 0.1018, 0.000399, 50.723)

_BLOSUM62_ORDER = 'ARNDCQEGHILKMFPSTWYV'

_BLOSUM62_ROWS = [' 4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0', '-1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3', '-2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3', '-2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3', ' 0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1', '-1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2', '-1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2', ' 0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3', '-2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3', '-1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3', '-1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1', '-1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2', '-1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1', '-2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1', '-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2', ' 1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2', ' 0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0', '-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3', '-2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1', ' 0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4']

_BLOSUM62: dict[str, dict[str, int]] = {aa1: {aa2: int(v) for aa2, v in zip(_BLOSUM62_ORDER, row.split())} for aa1, row in zip(_BLOSUM62_ORDER, _BLOSUM62_ROWS)}

def get_amino_acid_properties(one_letter_code: str) -> AminoAcidProperties | None:
    """Retourne None si le code n'est pas un des 20 acides aminés standard -- jamais une valeur inventée."""
    data = _AA_DATA.get(one_letter_code)
    if data is None:
        return None
    three_letter, mw, _c, p, v, kd, charge, polarity, aromatic = data
    return AminoAcidProperties(code_one_letter=one_letter_code, code_three_letter=three_letter, molecular_weight_da=mw, volume_a3=v, hydrophobicity_kd=kd, charge_physiological=charge, polarity=polarity, is_aromatic=aromatic)

def _grantham_distance(aa1: str, aa2: str) -> float:
    c1, p1, v1 = (_AA_DATA[aa1][2], _AA_DATA[aa1][3], _AA_DATA[aa1][4])
    c2, p2, v2 = (_AA_DATA[aa2][2], _AA_DATA[aa2][3], _AA_DATA[aa2][4])
    return _GRANTHAM_RHO * (_GRANTHAM_ALPHA * (c1 - c2) ** 2 + _GRANTHAM_BETA * (p1 - p2) ** 2 + _GRANTHAM_GAMMA * (v1 - v2) ** 2) ** 0.5

def build_physicochemical_change(ref_aa: str, alt_aa: str) -> PhysicochemicalChange | None:
    """
    ref_aa/alt_aa en code 1 lettre. Retourne None si l'un des deux codes
    n'est pas un des 20 acides aminés standard -- jamais une valeur
    inventée pour combler le vide.
    """
    wt = get_amino_acid_properties(ref_aa)
    mt = get_amino_acid_properties(alt_aa)
    if wt is None or mt is None:
        return None
    return PhysicochemicalChange(wild_type=wt, mutant=mt, mass_delta_da=mt.molecular_weight_da - wt.molecular_weight_da, volume_delta_a3=mt.volume_a3 - wt.volume_a3, hydrophobicity_delta_kd=mt.hydrophobicity_kd - wt.hydrophobicity_kd, charge_delta=mt.charge_physiological - wt.charge_physiological, polarity_changed=mt.polarity != wt.polarity, aromaticity_changed=mt.is_aromatic != wt.is_aromatic, grantham_distance=_grantham_distance(ref_aa, alt_aa), blosum62_score=_BLOSUM62[ref_aa][alt_aa])
