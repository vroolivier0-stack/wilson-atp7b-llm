"""
src/wilson_llm/orchestration/pipeline_state.py

État du pipeline et sa construction -- LA partie coûteuse (parsing +
résolution + evidence), à faire UNE SEULE FOIS par processus, jamais par
requête. Aucune logique de résolution d'une requête précise ici (cf.
variant_resolution.py) ni aucun appel LLM (cf. synthesis.py) -- cette
spécialisation se limite à : construire l'état, et définir les contrats de
données partagés entre les deux autres fichiers de ce paquet.

Chemins (corpus ClinVar, fichier gnomAD) passés en paramètres explicites à
build_pipeline_state() -- ce module reste agnostique de la lecture des
variables d'environnement, qui est la responsabilité de l'appelant.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from wilson_llm.config import Settings
from wilson_llm.domain import (
    AlphafoldStructural,
    BiologicalPortrait,
    ConsurfEvidence,
    EvidenceItem,
    ResidueContext,
    VariantEvidence,
    VariantIdentity,
)
from wilson_llm.evidence.source_builder import build_evidence_for_corpus
from wilson_llm.evidence.residue_builder import build_residue_context_for_corpus
from wilson_llm.generation.provider import LLMProvider, OllamaProvider
from wilson_llm.generation.synthesizer import SynthesisResult
from wilson_llm.ingestion.clinvar import iter_clinvar_files, parse_clinvar_corpus, read_clinvar_rows
from wilson_llm.ingestion.consurf import parse_consurf_grades
from wilson_llm.ingestion.gnomad import read_gnomad_rows
from wilson_llm.ingestion.structure import (
    extract_ca_coordinates,
    parse_alphafold_structural,
    parse_electrostatic_potential,
)
from wilson_llm.ingestion.uniprot import load_uniprot_variants_by_rsid
from wilson_llm.normalization.variants import VariantResolver


@dataclass
class WilsonPipelineState:
    """Tout ce qui est nécessaire pour répondre à une requête -- construit une fois, réutilisé ensuite."""
    identities: list[VariantIdentity]
    evidence_by_vid: dict[str, VariantEvidence]
    provider: LLMProvider
    system_prompt: str
    # Exposés séparément (pas juste dans `provider`) pour que l'appelant
    # puisse construire une clé de cache de synthèse (query, provider_name,
    # model_name) sans avoir à ré-interroger la config -- cf. session :
    # éviter qu'un changement de modèle en cours de session ne restitue
    # silencieusement une synthèse générée par un autre modèle.
    provider_name: str
    model_name: str
    # ConSurf/AlphaFold, joints par POSITION protéique (pas par variant) --
    # cf. evidence/residue_builder.py, build_residue_context(). Dicts vides
    # si les fichiers sources n'ont pas été fournis à build_pipeline_state() :
    # dégradation silencieuse gracieuse, jamais une exception.
    consurf_by_position: dict[int, ConsurfEvidence] = field(default_factory=dict)
    alphafold_by_position: dict[int, AlphafoldStructural] = field(default_factory=dict)
    # Pré-calculé une fois pour tout le corpus (même principe que
    # evidence_by_vid) -- cf. evidence/residue_builder.py, build_residue_context_for_corpus().
    residue_context_by_vid: dict[str, ResidueContext] = field(default_factory=dict)


@dataclass
class VariantAnalysisResult:
    """
    Ce que serving/dashboard.py affiche pour une requête donnée. Partagé
    entre variant_resolution.py (qui le produit, sans `.synthesis`) et
    synthesis.py (qui y ajoute `.synthesis`) -- défini ici pour éviter
    toute dépendance circulaire entre ces deux fichiers.
    """
    query: str
    identity: VariantIdentity | None = None
    evidence: VariantEvidence | None = None
    evidence_items: list[EvidenceItem] = field(default_factory=list)
    # Scores in silico déjà interprétés -- {score: {"raw":..., "interpretation":...}},
    # cf. evidence/score_interpretation.py. Jamais recalculé ici.
    insilico_scores: dict = field(default_factory=dict)
    # Axe "Conservation évolutive" (phyloP + ConSurf) -- volontairement
    # séparé de insilico_scores : la conservation mesure l'importance
    # évolutive d'une position, pas l'effet prédit d'une substitution.
    conservation_scores: dict = field(default_factory=dict)
    # Axe "Contexte structural" (AlphaFold pLDDT) -- DISTINCT de la
    # conservation : confiance du modèle prédit à cette position, pas son
    # importance évolutive.
    structure_scores: dict = field(default_factory=dict)
    # ResidueContext complet (ConSurf + AlphaFold + annotations UniProt de
    # domaines) -- None si aucune source ne couvre la position de ce variant.
    residue_context: ResidueContext | None = None
    # Conversion déterministe pour lecture humaine (ex. "≈ 3,1 allèles par
    # million") -- JAMAIS un qualificatif ("rare"/"très rare").
    rarity_display: str | None = None
    # Représentation biologique unique consommée par le dashboard ET le LLM.
    portrait: BiologicalPortrait | None = None
    synthesis: SynthesisResult | None = None
    error: str | None = None


def build_pipeline_state(
    clinvar_corpus_path: Path,
    gnomad_path: Path,
    settings: Settings,
    system_prompt_path: Path = Path("prompts/answer_system.txt"),
    consurf_grades_path: Path | None = None,
    alphafold_pdb_path: Path | None = None,
    uniprot_json_path: Path | None = None,
    electrostatic_dx_path: Path | None = None,
) -> WilsonPipelineState:
    """
    Construction coûteuse : parsing ClinVar + gnomAD (obligatoires) + ConSurf
    /AlphaFold/UniProt/électrostatique (OPTIONNELS -- si un chemin n'est pas
    fourni, la source correspondante est simplement absente du portrait,
    jamais une exception ni une valeur inventée). À appeler UNE FOIS par
    processus (l'appelant, ex. Streamlit via st.cache_resource, est
    responsable de ne pas la refaire à chaque requête).

    electrostatic_dx_path nécessite alphafold_pdb_path (mêmes coordonnées
    Cα réutilisées pour les deux) -- ignoré silencieusement si
    alphafold_pdb_path est absent, jamais une exception qui casserait le
    reste du pipeline pour une seule source optionnelle manquante.

    LIMITE DE PERFORMANCE CONNUE : l'extraction électrostatique lit le
    fichier DX en entier une fois (447 Mo mesurés sur le corpus réel,
    ~28-30s mesurés en session pour l'ensemble des 1465 positions). Coût
    UNIQUE au démarrage du processus, pas par requête.
    """
    reference = settings.pipeline.reference

    raw_candidates = parse_clinvar_corpus(clinvar_corpus_path, reference)
    resolver = VariantResolver(reference=reference)
    for candidate in raw_candidates:
        resolver.add_candidate(candidate)
    result = resolver.resolve_all()

    clinvar_rows = []
    for path in iter_clinvar_files(clinvar_corpus_path):
        clinvar_rows.extend(read_clinvar_rows(path))
    gnomad_rows = read_gnomad_rows(gnomad_path)

    uniprot_by_rsid = load_uniprot_variants_by_rsid(uniprot_json_path) if uniprot_json_path else {}
    evidence_by_vid = build_evidence_for_corpus(
        result.identities, clinvar_rows, gnomad_rows, uniprot_by_rsid=uniprot_by_rsid
    )

    consurf_by_position = parse_consurf_grades(consurf_grades_path) if consurf_grades_path else {}

    alphafold_by_position: dict = {}
    electrostatic_by_position: dict = {}
    if alphafold_pdb_path:
        alphafold_by_position = parse_alphafold_structural(alphafold_pdb_path)
        if electrostatic_dx_path:
            ca_coords = extract_ca_coordinates(alphafold_pdb_path)
            electrostatic_by_position = parse_electrostatic_potential(electrostatic_dx_path, ca_coords)

    residue_context_by_vid = build_residue_context_for_corpus(
        result.identities, reference.uniprot_accession, consurf_by_position, alphafold_by_position,
        electrostatic_by_position=electrostatic_by_position,
    )

    provider = OllamaProvider(
        model_name=settings.pipeline.llm.model_name,
        temperature=settings.pipeline.llm.temperature,
    )
    system_prompt = system_prompt_path.read_text(encoding="utf-8")

    return WilsonPipelineState(
        identities=result.identities,
        evidence_by_vid=evidence_by_vid,
        provider=provider,
        system_prompt=system_prompt,
        provider_name=settings.pipeline.llm.provider,
        model_name=settings.pipeline.llm.model_name,
        consurf_by_position=consurf_by_position,
        alphafold_by_position=alphafold_by_position,
        residue_context_by_vid=residue_context_by_vid,
    )
