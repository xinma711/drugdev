"""
Command-line interface for DrugDev pipeline.
"""

import argparse
import asyncio
import logging
import sys
from pathlib import Path

from drugdev import DrugDevCoordinator, DrugDevConfig


def setup_logging(verbose: bool = False) -> None:
    """Configure logging."""
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        handlers=[
            logging.StreamHandler(sys.stdout),
        ]
    )


def create_parser() -> argparse.ArgumentParser:
    """Create argument parser."""
    parser = argparse.ArgumentParser(
        prog='drugdev',
        description='AI-Powered Drug Development Pipeline',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run full pipeline with target sequence
  drugdev run --target-name "EGFR" --gene-symbol "EGFR" \\
              --sequence "MRPSGTAGAALLALLAALCPASRALEEKKV..." \\
              --indication "Non-small cell lung cancer" \\
              --modalities small_molecule peptide

  # Analyze a target
  drugdev analyze-target --uniprot-id P00533

  # Generate molecules for a target
  drugdev discover --target-file target.json --modalities antibody sirna

  # Create project
  drugdev create-project --name "EGFR Inhibitor" \\
                        --indication "NSCLC" \\
                        --therapeutic-area "Oncology"

For more information, visit: https://github.com/drugdev/drugdev
        """
    )

    # Global options
    parser.add_argument('-v', '--verbose', action='store_true',
                       help='Enable verbose output')
    parser.add_argument('-c', '--config', type=str,
                       help='Path to configuration file')
    parser.add_argument('-o', '--output', type=str, default='./output',
                       help='Output directory')

    subparsers = parser.add_subparsers(dest='command', help='Commands')

    # Run command - full pipeline
    run_parser = subparsers.add_parser('run', help='Run full drug development pipeline')
    run_parser.add_argument('--target-name', required=True,
                           help='Target protein name')
    run_parser.add_argument('--gene-symbol', required=True,
                           help='Gene symbol (e.g., EGFR)')
    run_parser.add_argument('--sequence', required=True,
                           help='Amino acid sequence')
    run_parser.add_argument('--indication', required=True,
                           help='Disease indication')
    run_parser.add_argument('--therapeutic-area', default='General',
                           help='Therapeutic area')
    run_parser.add_argument('--modalities', nargs='+',
                           default=['small_molecule'],
                           choices=['small_molecule', 'peptide', 'antibody',
                                   'sirna', 'aso', 'mrna', 'aptamer'],
                           help='Drug modalities to explore')
    run_parser.add_argument('--uniprot-id', help='UniProt accession ID')

    # Analyze target command
    analyze_parser = subparsers.add_parser('analyze-target',
                                           help='Analyze a drug target')
    analyze_parser.add_argument('--uniprot-id', help='UniProt accession ID')
    analyze_parser.add_argument('--sequence', help='Amino acid sequence')
    analyze_parser.add_argument('--gene-symbol', help='Gene symbol')
    analyze_parser.add_argument('--target-name', help='Target name')

    # Discover command
    discover_parser = subparsers.add_parser('discover',
                                            help='Discover molecules for a target')
    discover_parser.add_argument('--target-file', required=True,
                                help='Path to target JSON file')
    discover_parser.add_argument('--modalities', nargs='+',
                                default=['small_molecule'],
                                help='Drug modalities')
    discover_parser.add_argument('--num-molecules', type=int, default=100,
                                help='Number of molecules per modality')

    # ADMET command
    admet_parser = subparsers.add_parser('admet',
                                         help='Run ADMET predictions')
    admet_parser.add_argument('--molecules-file', required=True,
                             help='Path to molecules JSON file')

    # PCC command
    pcc_parser = subparsers.add_parser('pcc',
                                       help='Select preclinical candidate')
    pcc_parser.add_argument('--molecules-file', required=True,
                           help='Path to molecules JSON file')
    pcc_parser.add_argument('--target-file', required=True,
                           help='Path to target JSON file')

    # IND command
    ind_parser = subparsers.add_parser('ind',
                                       help='Generate IND package')
    ind_parser.add_argument('--project-file', required=True,
                           help='Path to project JSON file')

    # Create project command
    create_parser = subparsers.add_parser('create-project',
                                          help='Create a new project')
    create_parser.add_argument('--name', required=True,
                              help='Project name')
    create_parser.add_argument('--indication', required=True,
                              help='Disease indication')
    create_parser.add_argument('--therapeutic-area', required=True,
                              help='Therapeutic area')
    create_parser.add_argument('--target-gene',
                              help='Target gene symbol')

    return parser


async def run_pipeline(args: argparse.Namespace, config: DrugDevConfig) -> None:
    """Run full drug development pipeline."""
    coordinator = DrugDevCoordinator(config)

    project = await coordinator.run_full_pipeline(
        target_sequence=args.sequence,
        gene_symbol=args.gene_symbol,
        target_name=args.target_name,
        indication=args.indication,
        therapeutic_area=args.therapeutic_area,
        modalities=args.modalities,
    )

    print("\n" + "=" * 60)
    print("PIPELINE COMPLETE")
    print("=" * 60)
    print(project.get_summary())
    print(f"\nOutput saved to: {project.output_dir}")


async def analyze_target(args: argparse.Namespace, config: DrugDevConfig) -> None:
    """Analyze a drug target."""
    coordinator = DrugDevCoordinator(config)

    if args.uniprot_id:
        target = await coordinator.target_analyzer.analyze_from_uniprot(args.uniprot_id)
    elif args.sequence:
        target = await coordinator.analyze_target(
            sequence=args.sequence,
            gene_symbol=args.gene_symbol or "UNKNOWN",
            target_name=args.target_name or "Unknown Target",
        )
    else:
        print("Error: Must provide either --uniprot-id or --sequence")
        sys.exit(1)

    report = coordinator.target_analyzer.generate_analysis_report(target)
    print(report.analysis_report)


async def discover_molecules(args: argparse.Namespace, config: DrugDevConfig) -> None:
    """Discover molecules for a target."""
    import json

    # Load target
    with open(args.target_file) as f:
        target_data = json.load(f)

    from drugdev.models.target import Target
    target = Target.from_dict(target_data)

    coordinator = DrugDevCoordinator(config)
    molecules = await coordinator.discover_molecules_for_target(
        target=target,
        modalities=args.modalities,
        num_per_modality=args.num_molecules,
    )

    # Save results
    output_path = Path(config.output_dir) / "molecules.json"
    output_path.parent.mkdir(parents=True, exist_ok=True)

    results = {}
    for modality, mols in molecules.items():
        results[modality] = [m.to_dict() for m in mols]

    with open(output_path, 'w') as f:
        json.dump(results, f, indent=2)

    print(f"Discovered molecules saved to: {output_path}")
    for modality, mols in molecules.items():
        print(f"  {modality}: {len(mols)} molecules")


async def run_admet(args: argparse.Namespace, config: DrugDevConfig) -> None:
    """Run ADMET predictions."""
    print("ADMET prediction from file - implementation pending")


async def select_pcc(args: argparse.Namespace, config: DrugDevConfig) -> None:
    """Select preclinical candidate."""
    print("PCC selection from file - implementation pending")


async def generate_ind(args: argparse.Namespace, config: DrugDevConfig) -> None:
    """Generate IND package."""
    from drugdev.models.project import DrugProject

    project = DrugProject.load(args.project_file)

    coordinator = DrugDevCoordinator(config)

    # Would need PCC molecule and target from project
    print("IND generation from project - implementation pending")


async def create_project(args: argparse.Namespace, config: DrugDevConfig) -> None:
    """Create a new project."""
    from drugdev.models.project import DrugProject

    project = DrugProject(
        name=args.name,
        indication=args.indication,
        therapeutic_area=args.therapeutic_area,
        target_gene_symbol=args.target_gene,
    )

    output_path = project.save()
    print(f"Project created: {project.project_id}")
    print(f"Saved to: {output_path}")


def main() -> None:
    """Main entry point."""
    parser = create_parser()
    args = parser.parse_args()

    if not args.command:
        parser.print_help()
        sys.exit(0)

    setup_logging(args.verbose)

    # Load configuration
    if args.config:
        config = DrugDevConfig.from_yaml(args.config)
    else:
        config = DrugDevConfig.from_env()

    config.output_dir = args.output

    # Run appropriate command
    commands = {
        'run': run_pipeline,
        'analyze-target': analyze_target,
        'discover': discover_molecules,
        'admet': run_admet,
        'pcc': select_pcc,
        'ind': generate_ind,
        'create-project': create_project,
    }

    if args.command in commands:
        asyncio.run(commands[args.command](args, config))
    else:
        parser.print_help()


if __name__ == '__main__':
    main()
