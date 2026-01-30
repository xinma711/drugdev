#!/usr/bin/env python3
"""
Example: Analyze a drug target.

Demonstrates target structure prediction, binding site identification,
and druggability assessment.
"""

import asyncio
import logging

from drugdev import DrugDevCoordinator
from drugdev.modules.target_analysis import TargetAnalyzer
from drugdev.models.target import TargetType

logging.basicConfig(level=logging.INFO)


# Example: BCL2 (apoptosis regulator)
BCL2_SEQUENCE = """
MAHAGRTGYDNREIVMKYIHYKLSQRGYEWDAGDVGAAPPGAAPAPGIFSSQPGHTPHPAASRDPVARTSPLQTPA
APGAAAGPALSPVPPVVHLTLRQAGDDFSRRYRRDFAEMSSQLHLTPFTARGRFATVVEELFRDGVNWGRIVAFFEF
GGVMCVESVNREMSPLVDNIALWMTEYLNRHLHTWIQDNGGWDAFVELYGPSMRPLFDFSWLSLKTLLSLALVGACI
TLGAYLGHK
"""

BCL2_SEQUENCE = BCL2_SEQUENCE.replace("\n", "").replace(" ", "")


async def analyze_target_example():
    """Analyze BCL2 as a drug target."""
    print("=" * 60)
    print("Target Analysis Example: BCL2")
    print("=" * 60)

    # Initialize analyzer
    analyzer = TargetAnalyzer()

    # Analyze target
    target = await analyzer.analyze_target(
        sequence=BCL2_SEQUENCE,
        gene_symbol="BCL2",
        target_name="B-cell lymphoma 2",
        target_type=TargetType.PROTEIN,
        uniprot_id="P10415",
    )

    # Print results
    print(f"\nTarget: {target.name}")
    print(f"Gene: {target.gene_symbol}")
    print(f"UniProt: {target.uniprot_id}")
    print(f"Sequence length: {target.sequence_length} aa")

    print(f"\n--- Structure ---")
    if target.primary_structure:
        struct = target.primary_structure
        print(f"Source: {struct.source}")
        print(f"Confidence (pLDDT): {struct.plddt_score:.1f}" if struct.plddt_score else "")
    else:
        print("No structure available")

    print(f"\n--- Binding Sites ({len(target.binding_sites)}) ---")
    for i, site in enumerate(target.binding_sites[:5]):
        print(f"\n  Site {i+1}: {site.name}")
        print(f"    Type: {site.pocket_type}")
        print(f"    Volume: {site.volume:.0f} Å³")
        print(f"    Druggability: {site.druggability_score:.2f}")
        print(f"    Residues: {', '.join(site.residues[:5])}")

    print(f"\n--- Druggability ---")
    print(f"Level: {target.druggability.value}")
    print(f"Score: {target.druggability_score:.2f}")
    if target.druggability_reasons:
        print("Considerations:")
        for reason in target.druggability_reasons:
            print(f"  - {reason}")

    # Generate report
    report = analyzer.generate_analysis_report(target)
    print(f"\nRecommended modalities: {report.recommended_modalities}")

    return target


if __name__ == "__main__":
    asyncio.run(analyze_target_example())
