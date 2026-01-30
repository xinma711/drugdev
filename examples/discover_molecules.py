#!/usr/bin/env python3
"""
Example: Discover molecules for a target.

Demonstrates multi-modality drug discovery including
small molecules, peptides, and antibodies.
"""

import asyncio
import logging

from drugdev import DrugDevCoordinator
from drugdev.models.target import Target, TargetType

logging.basicConfig(level=logging.INFO)


async def discover_molecules_example():
    """Discover drug molecules for a target."""
    print("=" * 60)
    print("Molecule Discovery Example")
    print("=" * 60)

    # Create a simple target
    target = Target(
        target_id="TGT_EXAMPLE",
        name="Example Kinase",
        gene_symbol="EXKIN",
        target_type=TargetType.KINASE,
        sequence="M" + "A" * 299,  # Placeholder sequence
    )

    # Initialize coordinator
    coordinator = DrugDevCoordinator()

    # Discover molecules
    print("\nDiscovering molecules...")
    molecules = await coordinator.discover_molecules_for_target(
        target=target,
        modalities=["small_molecule", "peptide", "antibody"],
        num_per_modality=50,
    )

    # Print results
    for modality, mols in molecules.items():
        print(f"\n--- {modality.upper()} ({len(mols)} candidates) ---")

        # Show top 5
        top_mols = sorted(mols, key=lambda m: m.overall_score, reverse=True)[:5]
        for i, mol in enumerate(top_mols):
            print(f"\n  {i+1}. {mol.name}")
            print(f"     Type: {mol.molecule_type.value}")
            print(f"     Score: {mol.overall_score:.3f}")

            if hasattr(mol, 'smiles') and mol.smiles:
                print(f"     SMILES: {mol.smiles[:50]}...")
            if hasattr(mol, 'sequence') and mol.sequence:
                print(f"     Sequence: {mol.sequence[:30]}...")
            if hasattr(mol, 'molecular_weight'):
                print(f"     MW: {mol.molecular_weight:.1f} Da")

    # Summary
    total = sum(len(mols) for mols in molecules.values())
    print(f"\n--- Summary ---")
    print(f"Total molecules generated: {total}")

    return molecules


if __name__ == "__main__":
    asyncio.run(discover_molecules_example())
