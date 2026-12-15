"""
src/wilson_llm/ingestion/structure.py

Parse le fichier PDB AlphaFold (AF-P35670-F1-model_v6.pdb) pour extraire le
pLDDT ET l'environnement structural local par position protéique, plus
l'extraction du contexte électrostatique depuis la grille APBS réelle
(5a4dqywn-pot.dx, 447 Mo, même structure de référence).

--- pLDDT (déjà validé plus tôt en session) ---
Convention AlphaFold STANDARD, documentée : le pLDDT (score de confiance du
modèle, 0-100) est stocké dans la colonne B-factor du PDB (positions
61-66), identique pour tous les atomes d'un même résidu -- vérifié : 0
incohérence intra-résidu sur les 1465 positions du fichier réel.

--- Voisinage structural local (NOUVEAU, session) ---
local_contact_count : nombre de Cα d'AUTRES résidus dans un rayon de 8 Å du
Cα de la position -- proxy géométrique SIMPLE de densité de tassement
local, PAS un calcul de SASA (surface accessible au solvant) rigoureux, qui
nécessiterait un algorithme dédié (Shrake-Rupley) non implémenté ici.
Rayon de 8 Å : choix explicite documenté (valeur usuelle en biologie
structurale pour ce type de mesure), pas une constante universelle.
Vérifié sur le fichier réel : calcul complet (1465x1465 paires) en 0.7s,
Gly711 = 11 voisins (cohérent avec son classement "enfoui" par ConSurf).

--- Électrostatique APBS (NOUVEAU, session) ---
Fichier DX audité en détail cette session (jamais ouvert avant) :
- format OpenDX standard, grille 353x289x321 = 32 747 457 points
- unité POTENTIAL (kT/e), documentée dans l'en-tête du fichier lui-même
- repère spatial identique au PDB/PQR (mêmes coordonnées atomiques
  vérifiées, ex. Met1 : 27.961/17.520/29.667 dans les deux fichiers)
- origine et pas de grille lus directement dans l'en-tête, jamais supposés

Définition retenue : potentiel au Cα de la position (choix documenté dans
domain/models.py, ResidueContext). Extraction en UN SEUL passage streamé
sur le fichier (447 Mo, ~28s mesurés en session) pour TOUTES les positions
demandées simultanément -- jamais un passage par position (qui coûterait
32747457 * 72 lectures, totalement impraticable). Le fichier n'est jamais
chargé entièrement en mémoire.

IMPORTANT, répété ici comme dans domain/models.py : cette grille décrit la
structure de RÉFÉRENCE (wild-type) uniquement -- un seul calcul APBS, pas
de comparaison WT/mutant. Ne jamais présenter ce potentiel comme l'effet
électrostatique de la substitution.

Jointure avec le reste du pipeline : par POSITION protéique, comme ConSurf.
"""

from __future__ import annotations

import re
from pathlib import Path

from wilson_llm.domain import AlphafoldStructural


class StructureParsingError(RuntimeError):
    """Structure de fichier PDB/DX inattendue -- jamais absorbée silencieusement."""


def extract_ca_coordinates(path: Path, chain: str = "A") -> dict[int, tuple[float, float, float]]:
    """
    Retourne {position: (x, y, z)} des atomes Cα -- réutilisé à la fois
    pour le calcul de voisinage structural ET l'extraction électrostatique,
    pour ne parser le PDB qu'une seule fois par usage.
    """
    result: dict[int, tuple[float, float, float]] = {}
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        if line[12:16].strip() != "CA":
            continue
        try:
            pos = int(line[22:26].strip())
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError as e:
            raise StructureParsingError(f"{path} : ligne CA illisible : {line!r}") from e
        result[pos] = (x, y, z)

    if not result:
        raise StructureParsingError(f"{path} : aucun atome CA trouvé pour la chaîne {chain!r}.")
    return result


def compute_local_contact_counts(
    ca_coords: dict[int, tuple[float, float, float]], radius: float = 8.0
) -> dict[int, int]:
    """
    {position: nombre de Cα d'autres résidus dans le rayon donné} --
    O(n²), ~1465² ≈ 2.1M paires, mesuré à 0.7s sur le fichier réel.
    """
    radius_sq = radius * radius
    positions = list(ca_coords.items())
    result: dict[int, int] = {}
    for pos_i, (xi, yi, zi) in positions:
        count = 0
        for pos_j, (xj, yj, zj) in positions:
            if pos_j == pos_i:
                continue
            d2 = (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2
            if d2 <= radius_sq:
                count += 1
        result[pos_i] = count
    return result


def parse_alphafold_structural(
    path: Path, chain: str = "A", contact_radius: float = 8.0
) -> dict[int, AlphafoldStructural]:
    """
    Retourne {position: AlphafoldStructural} avec pLDDT ET
    local_contact_count -- remplace parse_alphafold_plddt() comme point
    d'entrée principal (les deux calculs partagent la même lecture du PDB).
    """
    ca_coords = extract_ca_coordinates(path, chain=chain)
    contact_counts = compute_local_contact_counts(ca_coords, radius=contact_radius)

    plddt_by_pos = parse_alphafold_plddt(path, chain=chain)

    result: dict[int, AlphafoldStructural] = {}
    for pos, structural in plddt_by_pos.items():
        result[pos] = AlphafoldStructural(
            chain=structural.chain,
            plddt=structural.plddt,
            local_contact_count=contact_counts.get(pos),
        )
    return result


def parse_alphafold_plddt(path: Path, chain: str = "A") -> dict[int, AlphafoldStructural]:
    """
    Retourne {position_protéique: AlphafoldStructural} pour la chaîne
    demandée (par défaut "A", seule chaîne présente dans le fichier réel).
    Conservée telle quelle (pLDDT seul) pour compatibilité -- utiliser
    parse_alphafold_structural() pour obtenir aussi local_contact_count.
    """
    result: dict[int, AlphafoldStructural] = {}
    found_any_atom = False

    for line in path.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        found_any_atom = True

        line_chain = line[21]
        if line_chain != chain:
            continue

        try:
            pos = int(line[22:26].strip())
            bfactor = float(line[60:66].strip())
        except ValueError as e:
            raise StructureParsingError(
                f"{path} : ligne ATOM illisible (position ou B-factor) : {line!r}"
            ) from e

        if pos not in result:
            result[pos] = AlphafoldStructural(chain=chain, plddt=bfactor)
        # Atomes suivants du même résidu : pLDDT déjà capturé, ignorés
        # (convention AlphaFold = valeur identique par résidu, vérifié sur
        # le fichier réel -- pas de moyenne ni de vérification répétée ici
        # par coût, la première valeur suffit).

    if not found_any_atom:
        raise StructureParsingError(f"{path} : aucune ligne ATOM trouvée -- fichier PDB invalide ou vide.")
    if not result:
        raise StructureParsingError(f"{path} : aucun atome trouvé pour la chaîne {chain!r}.")

    return result


_DX_HEADER_LINES = 11  # vérifié sur le fichier réel : 11 lignes avant "data follows"


def parse_electrostatic_potential(
    dx_path: Path,
    ca_coords: dict[int, tuple[float, float, float]],
    positions: set[int] | None = None,
) -> dict[int, float]:
    """
    Extrait le potentiel électrostatique (kT/e) au Cα de chaque position
    demandée, depuis la grille DX réelle -- UN SEUL passage streamé sur le
    fichier entier (447 Mo, ~28s mesurés en session pour un passage complet),
    jamais chargé intégralement en mémoire.

    positions=None (défaut) : extrait pour TOUTES les positions de
    ca_coords (comme ConSurf/pLDDT, couverture de la protéine entière) --
    le coût du passage est identique quel que soit le nombre de positions
    demandées (le fichier est de toute façon lu en entier une fois), donc
    aucune raison de se limiter aux positions déjà connues d'un corpus
    variant précis.

    Référentiel spatial IDENTIQUE au PDB/PQR (vérifié en session : mêmes
    coordonnées atomiques exactes) -- aucune conversion de repère nécessaire.
    """
    target_positions = positions if positions is not None else set(ca_coords.keys())

    with dx_path.open() as fh:
        header_lines = [fh.readline() for _ in range(_DX_HEADER_LINES)]

        counts_match = re.search(r"counts (\d+) (\d+) (\d+)", header_lines[4])
        origin_match = re.search(r"origin (\S+) (\S+) (\S+)", header_lines[5])
        if not counts_match or not origin_match:
            raise StructureParsingError(
                f"{dx_path} : en-tête DX inattendu -- 'counts'/'origin' introuvables sur les lignes "
                f"attendues. Format probablement différent de celui vérifié en session."
            )
        nx, ny, nz = map(int, counts_match.groups())
        origin = tuple(map(float, origin_match.groups()))
        delta_x = float(re.search(r"delta (\S+)", header_lines[6]).group(1))
        delta_y = float(header_lines[7].split()[2])
        delta_z = float(header_lines[8].split()[3])

        # Indices de grille cible pour chaque position demandée
        target_flat_indices: dict[int, int] = {}
        for pos in target_positions:
            coord = ca_coords.get(pos)
            if coord is None:
                continue
            i = round((coord[0] - origin[0]) / delta_x)
            j = round((coord[1] - origin[1]) / delta_y)
            k = round((coord[2] - origin[2]) / delta_z)
            if not (0 <= i < nx and 0 <= j < ny and 0 <= k < nz):
                continue  # position hors de la grille -- ignorée, jamais une valeur inventée
            target_flat_indices[i * (ny * nz) + j * nz + k] = pos

        wanted_indices = set(target_flat_indices.keys())
        result: dict[int, float] = {}
        count = 0
        remaining = len(wanted_indices)
        for line in fh:
            stripped = line.strip()
            if not stripped or stripped[0] not in "-0123456789":
                break  # fin de la section de données
            for token in stripped.split():
                if count in wanted_indices:
                    pos = target_flat_indices[count]
                    result[pos] = float(token)
                    remaining -= 1
                count += 1
            if remaining <= 0:
                break  # tous les indices cibles trouvés -- inutile de lire le reste du fichier

    return result