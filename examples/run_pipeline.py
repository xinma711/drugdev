#!/usr/bin/env python3
"""
Example: Run full drug development pipeline for EGFR target.

This example demonstrates the complete workflow from target analysis
to IND document preparation.
"""

import asyncio
import logging

from drugdev import DrugDevCoordinator, DrugDevConfig

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)


# Example EGFR sequence (truncated for demonstration)
EGFR_SEQUENCE = """
MRPSGTAGAALLALLAALCPASRALEEKKVCQGTSNKLTQLGTFEDHFLSLQRMFNNCEVVLGNLEITYVQRNYD
LSFLKTIQEVAGYVLIALNTVERIPLENLQIIRGNMYYENSYALAVLSNYDANKTGLKELPMRNLQEILHGAVRF
SNNPALCNVESIQWRDIVSSDFLSNMSMDFQNHLGSCQKCDPSCPNGSCWGAGEENCQKLTKIICAQQCSGRCRGK
SPSDCCHNQCAAGCTGPRESDCLVCRKFRDEATCKDTCPPLMLYNPTTYQMDVNPEGKYSFGATCVKKCPRNYVVT
DHGSCVRACGADSYEMEEDGVRKCKKCEGPCRKVCNGIGIGEFKDSLSINATNIKHFKNCTSISGDLHILPVAFKG
"""

# Clean sequence (remove whitespace)
EGFR_SEQUENCE = EGFR_SEQUENCE.replace("\n", "").replace(" ", "")


async def main():
    """Run the full drug development pipeline."""
    print("=" * 70)
    print("DrugDev - AI-Powered Drug Development Pipeline")
    print("Example: EGFR Inhibitor Discovery")
    print("=" * 70)

    # Initialize configuration
    config = DrugDevConfig.from_env()
    config.output_dir = "./output/egfr_example"

    # Initialize coordinator
    coordinator = DrugDevCoordinator(config)

    # Run full pipeline
    project = await coordinator.run_full_pipeline(
        target_sequence=EGFR_SEQUENCE,
        gene_symbol="EGFR",
        target_name="Epidermal Growth Factor Receptor",
        indication="Non-small cell lung cancer",
        therapeutic_area="Oncology",
        modalities=["small_molecule", "peptide"],
        constraints={
            "pk": {
                "min_bioavailability": 0.3,
                "max_clearance": 50,
            },
            "safety": {
                "max_ames": 0.3,
                "min_herg": 10,
            },
        },
    )

    # Print summary
    print("\n" + "=" * 70)
    print("PIPELINE COMPLETE")
    print("=" * 70)
    print(project.get_summary())

    # Print key results
    print("\n--- Key Results ---")

    if project.target_analysis:
        print(f"\nTarget Analysis:")
        print(f"  - Structure predicted: {project.target_analysis.structure_prediction_completed}")
        print(f"  - Binding sites: {project.target_analysis.binding_sites_identified}")
        print(f"  - Druggability: {project.target_analysis.druggability_assessment}")

    if project.molecule_discovery_results:
        print(f"\nMolecule Discovery:")
        for result in project.molecule_discovery_results:
            print(f"  - {result.modality}: {result.molecules_passing_filters} candidates")

    if project.pcc_result:
        print(f"\nPCC Selection:")
        print(f"  - Selected: {project.pcc_result.pcc_molecule_id}")
        print(f"  - Score: {project.pcc_result.overall_score:.1f}")
        print(f"  - Backups: {len(project.pcc_result.backup_molecules)}")

    if project.ind_result:
        print(f"\nIND Package:")
        print(f"  - Documents: {len(project.ind_result.documents_generated)}")
        print(f"  - Output: {project.ind_result.output_path}")

    print(f"\nProject saved to: {project.output_dir}")

    return project


if __name__ == "__main__":
    asyncio.run(main())
