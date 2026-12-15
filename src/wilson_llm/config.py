"""
src/config.py

Chargement et validation centralisée de la configuration.

Deux sources, jamais mélangées :

- variables d'environnement / .env (préfixées WILSON_) → tout ce qui dépend
  de LA MACHINE ou de l'environnement d'exécution : chemins, secrets, URL de
  base de données. Correspond à .env.example (à tenir synchronisé — pas
  encore rempli à ce stade du projet).

- configs/pipeline.yaml → tout ce qui est FONCTIONNEL, REPRODUCTIBLE et
  VERSIONNÉ : identifiants de référence biologiques utilisés pour les
  contrôles de cohérence (P35670, transcripts...), paramètres de
  normalisation, paramètres d'évaluation, et choix de génération LLM
  (provider, modèle, température) — un choix reproductible à versionner,
  PAS une variable d'environnement.

pipeline.yaml est un CONTRAT OBLIGATOIRE, pas un fallback silencieux :
fichier absent, fichier vide, ou clé inconnue → erreur explicite
(ConfigDict(extra="forbid") + PipelineConfigError). Une faute de frappe ou
un oubli ne doit jamais faire tourner le pipeline avec une valeur biologique
incorrecte sans que ce soit immédiatement visible.

Moteur de stockage : SQLite est VALIDÉ pour la V1 structured evidence à
cette volumétrie (~76 variants curés, ~2051 lignes gnomAD) — ce n'est plus
une question ouverte, contrairement à la version précédente de ce fichier.

Provider/modèle LLM (section `llm` de pipeline.yaml) restent Optional : cette
décision (AA-5) est encore ouverte, donc rien n'est codé en dur, mais le
contrat existe déjà pour ne pas avoir à le retoucher plus tard. La clé API,
elle, reste dans .env : ce n'est jamais un choix reproductible, c'est un secret.

Dépendances non encore déclarées dans pyproject.toml (à faire au prochain
fichier) : pydantic-settings, pyyaml.

Ce module ne définit volontairement AUCUN paramètre de retrieval documentaire
(embeddings, vector store, chunking...) : branche RAG différée, cf. décisions
architecturales précédentes.
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import Optional

import yaml
from pydantic import BaseModel, ConfigDict, Field, SecretStr, field_validator
from pydantic_settings import BaseSettings, SettingsConfigDict


class PipelineConfigError(RuntimeError):
    """Erreur de chargement de configs/pipeline.yaml — jamais absorbée silencieusement."""


# ---------------------------------------------------------------------------
# Configuration d'ENVIRONNEMENT (.env, préfixe WILSON_)
# ---------------------------------------------------------------------------

class EnvironmentSettings(BaseSettings):
    """
    Chargée depuis les variables d'environnement / .env.
    Toutes les variables sont préfixées WILSON_ pour éviter toute collision
    avec des noms génériques (LOG_LEVEL, DATA_ROOT, ENVIRONMENT...).
    """

    model_config = SettingsConfigDict(
        env_file=".env",
        env_file_encoding="utf-8",
        env_prefix="WILSON_",
        extra="ignore",
    )

    environment: str = Field(default="development")
    log_level: str = Field(default="INFO")

    data_root: Path = Field(default=Path("./data"))

    # Sources réelles du dashboard. Toutes sont des réglages de machine :
    # elles vivent donc dans .env et non dans pipeline.yaml. ClinVar + gnomAD
    # sont obligatoires pour l'application ; les autres enrichissent le portrait
    # quand elles sont disponibles.
    clinvar_corpus_path: Optional[Path] = None
    gnomad_path: Optional[Path] = None
    consurf_grades_path: Optional[Path] = None
    alphafold_pdb_path: Optional[Path] = None
    uniprot_json_path: Optional[Path] = None
    electrostatic_dx_path: Optional[Path] = None

    # SQLite validé pour la V1 (cf. docstring du module) — le chemin reste un
    # réglage par environnement, donc il reste ici et pas dans pipeline.yaml.
    database_url: str = Field(default="sqlite:///./data/processed/wilson_llm.db")

    # Secret : jamais dans un repr/log en clair grâce à SecretStr.
    llm_api_key: Optional[SecretStr] = None

    @field_validator("log_level")
    @classmethod
    def _check_log_level(cls, v: str) -> str:
        allowed = {"DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"}
        if v.upper() not in allowed:
            raise ValueError(f"log_level={v!r} invalide, attendu parmi {sorted(allowed)}")
        return v.upper()


# ---------------------------------------------------------------------------
# Configuration FONCTIONNELLE (configs/pipeline.yaml) — contrat obligatoire
# ---------------------------------------------------------------------------

class ReferenceConfig(BaseModel):
    """
    Identifiants de référence biologiques utilisés par normalization/ pour
    les contrôles de cohérence. AUCUNE valeur par défaut : ils doivent venir
    explicitement de pipeline.yaml, source unique de vérité — plus de
    duplication en dur dans le code Python.
    """
    model_config = ConfigDict(extra="forbid")

    uniprot_accession: str
    canonical_protein_length: int = Field(gt=0)
    clinvar_transcript: str
    gnomad_transcript: str
    # Assembly génomique canonique V1 (ex. "GRCh38"). Le resolver
    # (normalization/variants.py) ne fait AUCUN liftover : il compare les
    # coordonnées brutes telles quelles et lève une erreur si deux
    # candidats du même groupe fort arrivent avec des assemblies
    # différentes. C'est aux ingestors de produire cette seule assembly
    # quand la source en expose plusieurs (ex. ClinVar GRCh37 + GRCh38).
    genomic_assembly: str


class NormalizationConfig(BaseModel):
    """
    Paramètres de résolution VariantIdentity (cf. matrice de jointure discutée).
    Ce sont des hyperparamètres de pipeline légitimes, pas des faits
    biologiques : ils gardent une valeur par défaut, contrairement à
    ReferenceConfig.
    """
    model_config = ConfigDict(extra="forbid")

    require_genomic_key_for_variant_evidence: bool = True


class EvaluationConfig(BaseModel):
    """Paramètres du benchmark structuré (mapping/couverture/citations)."""
    model_config = ConfigDict(extra="forbid")

    benchmark_path: Path = Path("benchmarks/questions.jsonl")
    holdout_fraction: float = Field(default=0.2, ge=0.0, le=1.0)


class LLMConfig(BaseModel):
    """
    Choix reproductibles de génération — versionnés, PAS environnementaux :
    le même benchmark doit pouvoir dire précisément quel modèle a produit
    les résultats. La clé API reste dans .env (WILSON_LLM_API_KEY).

    Optionnel tant que le provider n'est pas choisi (décision AA-5 encore
    ouverte) : rien n'est codé en dur, mais le contrat existe déjà.
    """
    model_config = ConfigDict(extra="forbid")

    provider: str
    model_name: str
    temperature: float = Field(default=0.0, ge=0.0, le=2.0)


class PipelineConfig(BaseModel):
    """
    Racine de configs/pipeline.yaml. `reference` est obligatoire (pas de
    default) : un pipeline.yaml incomplet doit échouer au chargement plutôt
    que de tourner silencieusement avec de mauvaises valeurs biologiques.
    """
    model_config = ConfigDict(extra="forbid")

    reference: ReferenceConfig
    normalization: NormalizationConfig = Field(default_factory=NormalizationConfig)
    evaluation: EvaluationConfig = Field(default_factory=EvaluationConfig)
    llm: Optional[LLMConfig] = None


def load_pipeline_config(path: Path | str = Path("configs/pipeline.yaml")) -> PipelineConfig:
    """
    Charge configs/pipeline.yaml. CONTRAT OBLIGATOIRE, pas de fallback :

    - fichier absent                          → PipelineConfigError
    - fichier vide                            → PipelineConfigError
    - clé inconnue / section `reference` manquante → pydantic ValidationError
      (via extra="forbid" et l'absence de défaut sur ReferenceConfig)
    """
    path = Path(path)
    if not path.exists():
        raise PipelineConfigError(
            f"{path} est introuvable. C'est un contrat obligatoire, pas un "
            "fallback silencieux : le fichier doit exister et être rempli "
            "(section `reference` au minimum)."
        )
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not raw:
        raise PipelineConfigError(
            f"{path} est vide. Renseigne au minimum la section `reference` "
            "avant de démarrer le pipeline."
        )
    return PipelineConfig(**raw)


# ---------------------------------------------------------------------------
# Point d'entrée unique
# ---------------------------------------------------------------------------

class Settings(BaseModel):
    """Vue unifiée de la configuration — ce que le reste du code doit importer."""
    env: EnvironmentSettings
    pipeline: PipelineConfig


@lru_cache
def get_settings(pipeline_config_path: Path | str = Path("configs/pipeline.yaml")) -> Settings:
    """
    Point d'entrée unique de configuration.

    Mis en cache (lru_cache) pour n'être chargé/validé qu'une seule fois par
    processus. Accepte un chemin explicite pour pipeline.yaml afin de rester
    testable (ex. pointer vers une fixture en test).

    Échoue explicitement (PipelineConfigError ou pydantic ValidationError) si
    configs/pipeline.yaml est absent, vide, incomplet ou mal orthographié —
    c'est volontaire (cf. docstring du module).
    """
    return Settings(
        env=EnvironmentSettings(),
        pipeline=load_pipeline_config(pipeline_config_path),
    )