# DrugDev - AI-Powered Drug Development Pipeline

<p align="center">
  <img src="https://img.shields.io/badge/version-1.0.0-blue.svg" alt="Version">
  <img src="https://img.shields.io/badge/python-3.9+-green.svg" alt="Python">
  <img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="License">
</p>

**DrugDev** is a comprehensive AI-powered platform for end-to-end drug discovery and development. It integrates advanced AI agents, structural biology tools (AlphaFold), and industry-standard computational methods to streamline the journey from target identification to IND preparation.

## Features

### Target Analysis
- **AlphaFold/ESMFold Integration**: Automatic protein structure prediction
- **Binding Site Prediction**: fpocket-like pocket detection and druggability assessment
- **Druggability Assessment**: Multi-factor evaluation with modality recommendations

### Multi-Modality Drug Discovery
- **Small Molecules**: De novo generation, scaffold hopping, virtual screening
- **Peptides**: Linear, cyclic, stapled, and cell-penetrating peptide design
- **Antibodies**: CDR library generation, humanization, developability assessment
- **RNA Drugs**: siRNA, ASO, mRNA, and aptamer design with modification patterns

### ADMET Prediction
- **Absorption**: Caco-2, bioavailability, P-gp substrate prediction
- **Distribution**: Volume of distribution, plasma protein binding, BBB penetration
- **Metabolism**: CYP inhibition/substrate, metabolic stability
- **Excretion**: Clearance, half-life prediction
- **Toxicity**: Ames, hERG, hepatotoxicity, cardiotoxicity, and more

### PCC Selection
- **Multi-Criteria Evaluation**: Balanced scoring across efficacy, safety, PK, synthesis, IP
- **Pareto Optimization**: Multi-objective optimization for candidate selection
- **Automated Ranking**: Comprehensive scorecard generation

### IND Preparation
- **CTD Format**: ICH-compliant document structure
- **Automated Generation**: Module 2-5 document templates
- **Regulatory Support**: FDA, EMA, NMPA, PMDA compliance

## Installation

```bash
# Clone repository
git clone https://github.com/drugdev/drugdev.git
cd drugdev

# Install package
pip install -e .

# With chemistry support (RDKit)
pip install -e ".[chemistry]"

# With development tools
pip install -e ".[dev]"
```

## Quick Start

### Command Line Interface

```bash
# Run full pipeline
drugdev run \
  --target-name "Epidermal Growth Factor Receptor" \
  --gene-symbol "EGFR" \
  --sequence "MRPSGTAGAALLALLAALCPASRALEEKKVCQGTSNKLTQLGTFEDHFLSLQRMFNNCEVVLGNLEITYVQ..." \
  --indication "Non-small cell lung cancer" \
  --therapeutic-area "Oncology" \
  --modalities small_molecule peptide

# Analyze a target
drugdev analyze-target --uniprot-id P00533

# Create a new project
drugdev create-project \
  --name "EGFR Inhibitor Program" \
  --indication "NSCLC" \
  --therapeutic-area "Oncology"
```

### Python API

```python
import asyncio
from drugdev import DrugDevCoordinator, DrugDevConfig

async def main():
    # Initialize coordinator
    config = DrugDevConfig.from_env()
    coordinator = DrugDevCoordinator(config)

    # Run full pipeline
    project = await coordinator.run_full_pipeline(
        target_sequence="MRPSGTAGAALLALLAALCPASRALEEKKVCQGT...",
        gene_symbol="EGFR",
        target_name="Epidermal Growth Factor Receptor",
        indication="Non-small cell lung cancer",
        therapeutic_area="Oncology",
        modalities=["small_molecule", "peptide", "antibody"],
    )

    # Print summary
    print(project.get_summary())

    # Access results
    print(f"PCC: {project.pcc_result.pcc_molecule_id}")
    print(f"IND documents: {project.ind_result.output_path}")

asyncio.run(main())
```

### Step-by-Step Usage

```python
import asyncio
from drugdev import DrugDevCoordinator

async def step_by_step():
    coordinator = DrugDevCoordinator()

    # Step 1: Analyze target
    target = await coordinator.analyze_target(
        sequence="MRPSGTAGAALLALLAALCPASRALEEKKVCQGT...",
        gene_symbol="EGFR",
        target_name="EGFR",
    )
    print(f"Druggability: {target.druggability.value}")
    print(f"Binding sites: {len(target.binding_sites)}")

    # Step 2: Discover molecules
    molecules = await coordinator.discover_molecules_for_target(
        target=target,
        modalities=["small_molecule", "peptide"],
        num_per_modality=100,
    )

    # Step 3: ADMET prediction
    all_mols = molecules["small_molecule"] + molecules["peptide"]
    admet_reports = await coordinator.predict_admet_for_molecules(all_mols)

    # Step 4: PCC selection
    pcc_result = await coordinator.select_pcc(all_mols, target)
    print(f"PCC selected: {pcc_result.pcc_molecule_id}")

asyncio.run(step_by_step())
```

## Configuration

Create a `config.yaml` file:

```yaml
# AlphaFold settings
alphafold:
  api_endpoint: "https://alphafold.ebi.ac.uk/api"
  model_version: "v4"
  use_multimer: true

# ADMET thresholds
admet:
  max_ames_probability: 0.3
  max_herg_ic50: 10.0
  min_bioavailability: 0.3
  max_clearance: 100.0

# PCC selection weights
pcc:
  weight_efficacy: 0.30
  weight_selectivity: 0.15
  weight_admet: 0.25
  weight_pk: 0.15
  weight_synthesis: 0.10
  weight_ip: 0.05

# IND settings
ind:
  regulatory_region: "FDA"
  include_cmc: true
  include_pharmacology: true
  include_toxicology: true
  include_clinical_protocol: true

# LLM settings
llm:
  provider: "anthropic"
  model: "claude-sonnet-4-20250514"
  max_tokens: 8192

# Output settings
output_dir: "./output"
cache_dir: "./cache"
log_level: "INFO"
```

Load configuration:
```python
from drugdev import DrugDevConfig

config = DrugDevConfig.from_yaml("config.yaml")
# or
config = DrugDevConfig.from_env()  # Uses environment variables
```

## Architecture

```
drugdev/
├── agents/              # AI agents for pipeline orchestration
│   ├── coordinator.py   # Main pipeline coordinator
│   └── base.py          # Base agent class
├── modules/             # Functional modules
│   ├── target_analysis/ # Target structure and druggability
│   │   ├── alphafold.py # AlphaFold/ESMFold integration
│   │   ├── binding_site.py
│   │   └── druggability.py
│   ├── molecule_discovery/
│   │   ├── small_molecule.py
│   │   ├── peptide.py
│   │   ├── antibody.py
│   │   └── rna.py
│   ├── admet/           # ADMET prediction
│   │   ├── toxicity.py
│   │   ├── pharmacokinetics.py
│   │   └── pharmacodynamics.py
│   ├── pcc/             # PCC selection
│   │   ├── evaluator.py
│   │   └── optimizer.py
│   └── ind/             # IND document generation
├── models/              # Data models
│   ├── target.py
│   ├── molecule.py
│   └── project.py
├── config.py            # Configuration management
└── cli.py               # Command-line interface
```

## Supported Drug Modalities

| Modality | Design Methods | Key Features |
|----------|---------------|--------------|
| Small Molecules | De novo, scaffold hopping, fragment-based | Lipinski filtering, PAINS alerts, docking |
| Peptides | Interface-based, library design | Cyclic, stapled, CPP, stability optimization |
| Antibodies | CDR library, humanization | Developability, Fc engineering |
| siRNA | Target site selection | Off-target minimization, modification patterns |
| ASO | Gapmer design | LNA/PS modifications |
| mRNA | Codon optimization | UTR design, modified nucleosides |
| Aptamers | SELEX simulation | Structure prediction |

## Output

The pipeline generates:

1. **Project Files** (`output/PROJ_xxx/`)
   - `project.json` - Complete project data
   - `molecules/` - Generated molecules by modality
   - `reports/` - Analysis reports

2. **IND Package** (`output/PROJ_xxx/ind_package/`)
   - Module 2: CTD Summaries
   - Module 3: Quality (CMC)
   - Module 4: Nonclinical
   - Module 5: Clinical Protocol
   - `index.json` - Document index

## Environment Variables

```bash
# LLM API keys
export ANTHROPIC_API_KEY="your-key"
export OPENAI_API_KEY="your-key"  # Alternative

# Tool paths
export ALPHAFOLD_DB_PATH="/path/to/alphafold/db"
export AUTODOCK_PATH="/usr/local/bin/autodock_vina"

# Output
export DRUGDEV_OUTPUT_DIR="./output"
```

## Contributing

Contributions are welcome! Please see [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines.

## License

MIT License - see [LICENSE](LICENSE) for details.

## Citation

If you use DrugDev in your research, please cite:

```bibtex
@software{drugdev2024,
  title={DrugDev: AI-Powered Drug Development Pipeline},
  author={DrugDev AI Team},
  year={2024},
  url={https://github.com/drugdev/drugdev}
}
```

## Acknowledgments

- AlphaFold/DeepMind for protein structure prediction
- ESMFold/Meta AI for fast structure prediction
- RDKit community for cheminformatics tools
- Anthropic for Claude AI models
