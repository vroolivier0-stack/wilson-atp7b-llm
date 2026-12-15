"""Translate conservation and physicochemical evidence."""

from __future__ import annotations

from wilson_llm.domain import ConsurfEvidence, EvidenceItem, GnomadEvidence, GnomadMatchStatus, InfoPanel, PhysicochemicalChange, PortraitSection, SourceReference
from wilson_llm.evidence.score_interpretation import CONSURF_HIGH_GRADE_THRESHOLD, PHYLOP_CONSERVED_THRESHOLD
from wilson_llm.evidence.portrait_observations import _provenance_url

_AA_FRENCH_NAME = {'Ala': 'Alanine', 'Arg': 'Arginine', 'Asn': 'Asparagine', 'Asp': 'Acide aspartique', 'Cys': 'Cystéine', 'Gln': 'Glutamine', 'Glu': 'Acide glutamique', 'Gly': 'Glycine', 'His': 'Histidine', 'Ile': 'Isoleucine', 'Leu': 'Leucine', 'Lys': 'Lysine', 'Met': 'Méthionine', 'Phe': 'Phénylalanine', 'Pro': 'Proline', 'Ser': 'Sérine', 'Thr': 'Thréonine', 'Trp': 'Tryptophane', 'Tyr': 'Tyrosine', 'Val': 'Valine'}

_POLARITY_FR = {'apolaire': 'apolaire', 'polaire non chargé': 'polaire non chargée', 'chargé positif': 'chargée positivement', 'chargé négatif': 'chargée négativement', 'basique (faiblement chargé)': 'basique, faiblement chargée à pH physiologique'}

def build_conservation_section(gnomad: GnomadEvidence | None, consurf: ConsurfEvidence | None, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    phylop = gnomad.phylop if gnomad and gnomad.status == GnomadMatchStatus.MATCHED else None
    consurf_grade = consurf.grade if consurf else None
    if phylop is None and consurf_grade is None:
        return None
    phylop_strong = phylop is not None and phylop >= PHYLOP_CONSERVED_THRESHOLD
    consurf_strong = consurf_grade is not None and consurf_grade >= CONSURF_HIGH_GRADE_THRESHOLD
    if consurf_grade is not None:
        if consurf_strong:
            statement = "Cette position a très peu changé au cours de l'évolution, ce qui suggère une contrainte fonctionnelle ou structurale sur cette position."
        else:
            statement = 'Cette position ne montre pas de signe marqué de contrainte évolutive particulière selon la méthode disponible.'
        if phylop is not None:
            direction_word = 'plus lente' if phylop > 0 else 'plus rapide' if phylop < 0 else 'comparable'
            if phylop_strong == consurf_strong:
                statement += f' Une seconde mesure indique une évolution {direction_word} que le modèle neutre à cette position, cohérente avec cette observation.'
            else:
                statement += f' Une seconde mesure indique une évolution {direction_word} que le modèle neutre à cette position, ce qui ne converge pas entièrement avec la première mesure.'
    else:
        direction_word = 'plus lente' if phylop > 0 else 'plus rapide' if phylop < 0 else 'comparable'
        statement = f"Une mesure de conservation indique une évolution {direction_word} que le modèle neutre à cette position. Aucune classification catégorielle n'est appliquée ici en l'absence d'une seconde méthode de conservation disponible pour cette position."
    info_body = "Première méthode (ConSurf) -- estime à quel point une position varie parmi des séquences apparentées alignées. Échelle 1 (variable) à 9 (le plus conservé), documentée par l'outil lui-même."
    if consurf_grade is not None:
        info_body += f' Pour cette position : {consurf_grade}/9.'
        if consurf is not None:
            if consurf.confidence_low is not None and consurf.confidence_high is not None:
                info_body += f' Intervalle de confiance : {consurf.confidence_low:.3g} à {consurf.confidence_high:.3g}.'
            if consurf.buried_exposed:
                be_fr = 'enfoui' if consurf.buried_exposed == 'b' else 'exposé'
                info_body += f' Résidu {be_fr} dans la structure.'
            if consurf.functional_structural:
                fs_fr = 'structural' if consurf.functional_structural == 's' else 'fonctionnel'
                info_body += f" Classé {fs_fr} par l'analyse."
            if consurf.msa_coverage is not None:
                info_body += f" Couverture de l'alignement : {consurf.msa_coverage * 100:.1f}%."
            if consurf.residue_variety:
                info_body += f' Variété observée à cette position : {consurf.residue_variety}.'
    info_body += "\n\nSeconde méthode (phyloP) -- compare l'évolution observée à cette position à celle attendue sous évolution neutre (absence de contrainte particulière), sur un alignement de mammifères (projet Zoonomia)."
    if phylop is not None:
        info_body += f' Valeur observée : {phylop:.3g}.'
    info_body += f" Seuil de référence Zoonomia : {PHYLOP_CONSERVED_THRESHOLD} (FDR 0,05 sur cet alignement précis).\n\nRÉSERVE MÉTHODOLOGIQUE (choix documenté) : ce seuil provient d'une analyse sur un alignement de référence particulier (Zoonomia, 240 mammifères) ; la colonne phyloP utilisée ici (extraction gnomAD) n'a pas été formellement recoupée avec cet alignement exact. En conséquence, ce projet n'utilise PLUS ce seuil comme frontière catégorielle dure lorsque phyloP est la SEULE méthode disponible -- il reste alors une contextualisation (valeur et direction), pas une classification ferme. Quand ConSurf est également disponible, c'est son seuil (documenté par l'outil lui-même, sans cette ambiguïté) qui porte la classification catégorielle affichée.\n\nLimite générale : ces mesures renseignent sur l'importance évolutive de la position, pas directement sur l'effet de cette substitution précise."
    sources = []
    consurf_item = next((i for i in evidence_items if i.type == 'consurf_conservation'), None)
    if consurf_item and consurf_grade is not None:
        sources.append(SourceReference(evidence_id=consurf_item.evidence_id, label='ConSurf', result_summary=f'grade {consurf_grade}/9', external_url=_provenance_url(consurf_item)))
    conservation_item = next((i for i in evidence_items if i.type == 'gnomad_conservation'), None)
    if conservation_item and phylop is not None:
        sources.append(SourceReference(evidence_id=conservation_item.evidence_id, label='phyloP', result_summary=f'{phylop:.3g}', external_url=_provenance_url(conservation_item)))
    visual_data = {}
    if consurf_grade is not None:
        visual_data['consurf_grade'] = consurf_grade
    if phylop is not None:
        visual_data['phylop'] = phylop
    section = PortraitSection(section_id='conservation', title="Cette position a-t-elle été préservée au cours de l'évolution ?", biological_statement=statement, info_panels=[InfoPanel(title='Comment cette conservation est-elle mesurée ?', body=info_body)], visual_data=visual_data)
    return (section, sources)

def build_physicochemistry_section(pc: PhysicochemicalChange | None, evidence_items: list[EvidenceItem]) -> tuple[PortraitSection, list[SourceReference]] | None:
    if pc is None:
        return None
    wt_name = _AA_FRENCH_NAME.get(pc.wild_type.code_three_letter, pc.wild_type.code_three_letter)
    clauses = []
    if pc.mutant.volume_a3 > pc.wild_type.volume_a3:
        clauses.append('plus volumineux')
    elif pc.mutant.volume_a3 < pc.wild_type.volume_a3:
        clauses.append('plus petit')
    if pc.mutant.is_aromatic and (not pc.wild_type.is_aromatic):
        clauses.append("doté d'un cycle aromatique")
    elif pc.wild_type.is_aromatic and (not pc.mutant.is_aromatic):
        clauses.append('perdant le cycle aromatique')
    if pc.charge_delta > 0:
        clauses.append('introduisant une charge positive' if pc.wild_type.charge_physiological == 0 else 'rendant la charge plus positive')
    elif pc.charge_delta < 0:
        clauses.append('introduisant une charge négative' if pc.wild_type.charge_physiological == 0 else 'rendant la charge plus négative')
    if pc.polarity_changed:
        clauses.append(f'de polarité {_POLARITY_FR.get(pc.mutant.polarity, pc.mutant.polarity)}')
    if pc.hydrophobicity_delta_kd > 0:
        clauses.append('plus hydrophobe')
    elif pc.hydrophobicity_delta_kd < 0:
        clauses.append('moins hydrophobe')
    main_clause = ', '.join(clauses) if clauses else 'aux propriétés globalement comparables'
    special_note = ''
    if pc.wild_type.code_three_letter == 'Gly':
        special_note = f' La {wt_name.lower()}, dépourvue de chaîne latérale, offre une flexibilité conformationnelle inégalée par les autres acides aminés.'
    elif pc.wild_type.code_three_letter == 'Pro':
        special_note = f' La {wt_name.lower()}, dont la chaîne latérale forme un cycle avec le squelette peptidique, impose une rigidité conformationnelle inhabituelle parmi les acides aminés.'
    statement = f'{wt_name} est remplacée par un acide aminé {main_clause}.{special_note}'
    info_body = f"Distance de Grantham -- combine composition chimique, polarité et volume pour estimer la dissemblance entre deux acides aminés (Grantham, 1974). Pour cette paire : {pc.grantham_distance:.0f}, sur une échelle allant jusqu'à environ 215 (la plus grande dissemblance connue entre deux acides aminés parmi les 20 standards).\n\nBLOSUM62 -- fréquence à laquelle cette substitution est observée dans des protéines apparentées (Henikoff & Henikoff, 1992). Valeur : {pc.blosum62_score:+d}.\n\nVolume : {pc.wild_type.volume_a3:.0f} Å³ → {pc.mutant.volume_a3:.0f} Å³ (Δ{pc.volume_delta_a3:+.0f} Å³).\nMasse : {pc.wild_type.molecular_weight_da:.1f} Da → {pc.mutant.molecular_weight_da:.1f} Da (Δ{pc.mass_delta_da:+.1f} Da).\nHydrophobicité (Kyte-Doolittle) : {pc.wild_type.hydrophobicity_kd:+.1f} → {pc.mutant.hydrophobicity_kd:+.1f} (Δ{pc.hydrophobicity_delta_kd:+.1f}).\nCharge physiologique : {pc.wild_type.charge_physiological:+.0f} → {pc.mutant.charge_physiological:+.0f}.\nPolarité : {_POLARITY_FR.get(pc.wild_type.polarity, pc.wild_type.polarity)} → {_POLARITY_FR.get(pc.mutant.polarity, pc.mutant.polarity)}.\n\nCes mesures décrivent la nature du changement. Elles ne démontrent pas, à elles seules, un effet sur la fonction de la protéine."
    sources = []
    pc_item = next((i for i in evidence_items if i.type == 'physicochemical_change'), None)
    if pc_item:
        sources.append(SourceReference(evidence_id=pc_item.evidence_id, label='Propriétés physico-chimiques', result_summary=f'{pc.wild_type.code_three_letter}→{pc.mutant.code_three_letter}, Grantham {pc.grantham_distance:.0f}/215, BLOSUM62 {pc.blosum62_score:+d}', method_note='Grantham (1974) / BLOSUM62 (Henikoff & Henikoff, 1992)', external_url=_provenance_url(pc_item)))
    visual_data = {'wild_type': {'code': pc.wild_type.code_three_letter, 'mass_da': pc.wild_type.molecular_weight_da, 'volume_a3': pc.wild_type.volume_a3, 'hydrophobicity_kd': pc.wild_type.hydrophobicity_kd, 'charge': pc.wild_type.charge_physiological, 'polarity': pc.wild_type.polarity, 'is_aromatic': pc.wild_type.is_aromatic}, 'mutant': {'code': pc.mutant.code_three_letter, 'mass_da': pc.mutant.molecular_weight_da, 'volume_a3': pc.mutant.volume_a3, 'hydrophobicity_kd': pc.mutant.hydrophobicity_kd, 'charge': pc.mutant.charge_physiological, 'polarity': pc.mutant.polarity, 'is_aromatic': pc.mutant.is_aromatic}, 'grantham_distance': pc.grantham_distance, 'blosum62_score': pc.blosum62_score}
    section = PortraitSection(section_id='physicochemistry', title='Que change cette mutation dans la protéine ?', biological_statement=statement, info_panels=[InfoPanel(title='Comment cette différence est-elle évaluée ?', body=info_body)], visual_data=visual_data)
    return (section, sources)
