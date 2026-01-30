"""
Configuration system for DrugDev pipeline.

Manages API keys, tool paths, model settings, and pipeline parameters.
"""

import os
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any
from pathlib import Path
import json
import yaml


@dataclass
class AlphaFoldConfig:
    """Configuration for AlphaFold integration."""
    api_endpoint: str = "https://alphafold.ebi.ac.uk/api"
    model_version: str = "v4"
    use_multimer: bool = True
    num_recycles: int = 3
    max_template_date: str = "2024-01-01"
    local_db_path: Optional[str] = None


@dataclass
class DockingConfig:
    """Configuration for molecular docking tools."""
    autodock_path: str = "/usr/local/bin/autodock_vina"
    gnina_path: str = "/usr/local/bin/gnina"
    diffdock_endpoint: Optional[str] = None
    exhaustiveness: int = 32
    num_poses: int = 10


@dataclass
class MoleculeGeneratorConfig:
    """Configuration for molecule generation."""
    # Small molecule
    reinvent_endpoint: Optional[str] = None
    molgpt_model: str = "chembl_pretrained"

    # Peptide
    peptide_max_length: int = 50
    use_cyclic: bool = True

    # Antibody
    igfold_path: Optional[str] = None
    absci_endpoint: Optional[str] = None

    # RNA
    rna_max_length: int = 100
    use_modified_bases: bool = True


@dataclass
class ADMETConfig:
    """Configuration for ADMET prediction."""
    # Toxicity
    protox_endpoint: str = "https://tox-new.charite.de/protox3/api"
    use_derek_nexus: bool = False

    # ADME
    admetlab_endpoint: str = "https://admetlab.org/api/v2"
    pkcsm_endpoint: Optional[str] = None

    # Pharmacodynamics
    use_binding_kinetics: bool = True

    # Thresholds
    max_ames_probability: float = 0.3
    max_herg_ic50: float = 10.0  # μM
    min_bioavailability: float = 0.3
    max_clearance: float = 100.0  # mL/min/kg


@dataclass
class PCCConfig:
    """Configuration for PCC candidate selection."""
    # Scoring weights
    weight_efficacy: float = 0.30
    weight_selectivity: float = 0.15
    weight_admet: float = 0.25
    weight_pk: float = 0.15
    weight_synthesis: float = 0.10
    weight_ip: float = 0.05

    # Thresholds
    min_potency_nm: float = 100.0  # nM
    min_selectivity_fold: float = 100.0
    max_candidates: int = 5


@dataclass
class INDConfig:
    """Configuration for IND document preparation."""
    output_format: str = "pdf"  # pdf, docx, html
    include_cmc: bool = True
    include_pharmacology: bool = True
    include_toxicology: bool = True
    include_clinical_protocol: bool = True
    regulatory_region: str = "FDA"  # FDA, EMA, NMPA, PMDA
    template_path: Optional[str] = None


@dataclass
class LLMConfig:
    """Configuration for LLM agents."""
    provider: str = "anthropic"
    model: str = "claude-sonnet-4-20250514"
    max_tokens: int = 8192
    temperature: float = 0.1
    api_key: Optional[str] = None

    # Agent settings
    max_iterations: int = 10
    use_tools: bool = True
    verbose: bool = True


@dataclass
class DrugDevConfig:
    """
    Main configuration class for the DrugDev pipeline.

    Example usage:
        config = DrugDevConfig.from_yaml("config.yaml")
        config = DrugDevConfig.from_env()
    """
    # Sub-configurations
    alphafold: AlphaFoldConfig = field(default_factory=AlphaFoldConfig)
    docking: DockingConfig = field(default_factory=DockingConfig)
    molecule_generator: MoleculeGeneratorConfig = field(default_factory=MoleculeGeneratorConfig)
    admet: ADMETConfig = field(default_factory=ADMETConfig)
    pcc: PCCConfig = field(default_factory=PCCConfig)
    ind: INDConfig = field(default_factory=INDConfig)
    llm: LLMConfig = field(default_factory=LLMConfig)

    # General settings
    project_name: str = "DrugDev Project"
    output_dir: str = "./output"
    cache_dir: str = "./cache"
    log_level: str = "INFO"

    # Database connections
    chembl_db_path: Optional[str] = None
    pdb_mirror_path: Optional[str] = None

    def __post_init__(self):
        """Ensure directories exist."""
        Path(self.output_dir).mkdir(parents=True, exist_ok=True)
        Path(self.cache_dir).mkdir(parents=True, exist_ok=True)

    @classmethod
    def from_yaml(cls, path: str) -> "DrugDevConfig":
        """Load configuration from YAML file."""
        with open(path, 'r') as f:
            data = yaml.safe_load(f)
        return cls._from_dict(data)

    @classmethod
    def from_json(cls, path: str) -> "DrugDevConfig":
        """Load configuration from JSON file."""
        with open(path, 'r') as f:
            data = json.load(f)
        return cls._from_dict(data)

    @classmethod
    def from_env(cls) -> "DrugDevConfig":
        """Load configuration from environment variables."""
        config = cls()

        # LLM API keys
        if api_key := os.getenv("ANTHROPIC_API_KEY"):
            config.llm.api_key = api_key
        elif api_key := os.getenv("OPENAI_API_KEY"):
            config.llm.provider = "openai"
            config.llm.api_key = api_key

        # Tool paths
        if path := os.getenv("ALPHAFOLD_DB_PATH"):
            config.alphafold.local_db_path = path
        if path := os.getenv("AUTODOCK_PATH"):
            config.docking.autodock_path = path
        if path := os.getenv("GNINA_PATH"):
            config.docking.gnina_path = path

        # Output settings
        if output_dir := os.getenv("DRUGDEV_OUTPUT_DIR"):
            config.output_dir = output_dir

        return config

    @classmethod
    def _from_dict(cls, data: Dict[str, Any]) -> "DrugDevConfig":
        """Create configuration from dictionary."""
        config = cls()

        # Map nested configs
        config_mapping = {
            "alphafold": (AlphaFoldConfig, "alphafold"),
            "docking": (DockingConfig, "docking"),
            "molecule_generator": (MoleculeGeneratorConfig, "molecule_generator"),
            "admet": (ADMETConfig, "admet"),
            "pcc": (PCCConfig, "pcc"),
            "ind": (INDConfig, "ind"),
            "llm": (LLMConfig, "llm"),
        }

        for key, (config_class, attr_name) in config_mapping.items():
            if key in data:
                setattr(config, attr_name, config_class(**data[key]))

        # Set top-level attributes
        for key in ["project_name", "output_dir", "cache_dir", "log_level",
                    "chembl_db_path", "pdb_mirror_path"]:
            if key in data:
                setattr(config, key, data[key])

        return config

    def to_dict(self) -> Dict[str, Any]:
        """Convert configuration to dictionary."""
        return {
            "alphafold": self.alphafold.__dict__,
            "docking": self.docking.__dict__,
            "molecule_generator": self.molecule_generator.__dict__,
            "admet": self.admet.__dict__,
            "pcc": self.pcc.__dict__,
            "ind": self.ind.__dict__,
            "llm": self.llm.__dict__,
            "project_name": self.project_name,
            "output_dir": self.output_dir,
            "cache_dir": self.cache_dir,
            "log_level": self.log_level,
            "chembl_db_path": self.chembl_db_path,
            "pdb_mirror_path": self.pdb_mirror_path,
        }

    def save_yaml(self, path: str) -> None:
        """Save configuration to YAML file."""
        with open(path, 'w') as f:
            yaml.dump(self.to_dict(), f, default_flow_style=False)

    def save_json(self, path: str) -> None:
        """Save configuration to JSON file."""
        with open(path, 'w') as f:
            json.dump(self.to_dict(), f, indent=2)
