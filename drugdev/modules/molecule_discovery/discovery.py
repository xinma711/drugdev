"""
Main molecule discovery orchestrator.
"""

import logging
from typing import Dict, List, Optional, Any
import asyncio

from drugdev.models.target import Target
from drugdev.models.molecule import Molecule, SmallMolecule, Peptide, Antibody, RNADrug
from drugdev.models.project import MoleculeDiscoveryResult
from drugdev.modules.molecule_discovery.small_molecule import (
    SmallMoleculeGenerator, GenerationConfig
)
from drugdev.modules.molecule_discovery.peptide import (
    PeptideGenerator, PeptideDesignConfig
)
from drugdev.modules.molecule_discovery.antibody import (
    AntibodyGenerator, AntibodyDesignConfig
)
from drugdev.modules.molecule_discovery.rna import (
    RNADrugGenerator, RNADesignConfig
)
from drugdev.config import DrugDevConfig

logger = logging.getLogger(__name__)


class MoleculeDiscovery:
    """
    Main orchestrator for molecule discovery across all modalities.

    Coordinates:
    - Small molecule generation and optimization
    - Peptide design
    - Antibody discovery
    - RNA drug design
    """

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize molecule discovery pipeline."""
        self.config = config or DrugDevConfig()
        self.small_molecule_gen = SmallMoleculeGenerator(config)
        self.peptide_gen = PeptideGenerator(config)
        self.antibody_gen = AntibodyGenerator(config)
        self.rna_gen = RNADrugGenerator(config)

    async def discover_molecules(
        self,
        target: Target,
        modalities: List[str],
        num_per_modality: int = 100,
        constraints: Optional[Dict[str, Any]] = None
    ) -> Dict[str, List[Molecule]]:
        """
        Discover drug candidates across specified modalities.

        Args:
            target: Target for drug discovery
            modalities: List of modalities to explore
            num_per_modality: Number of candidates per modality
            constraints: Optional constraints (PK, safety, etc.)

        Returns:
            Dictionary mapping modality to list of molecules
        """
        logger.info(f"Starting molecule discovery for {target.name}")
        logger.info(f"Modalities: {modalities}")

        results = {}
        tasks = []

        # Create discovery tasks for each modality
        for modality in modalities:
            if modality == "small_molecule":
                task = self._discover_small_molecules(
                    target, num_per_modality, constraints
                )
            elif modality == "peptide":
                task = self._discover_peptides(
                    target, num_per_modality, constraints
                )
            elif modality == "antibody":
                task = self._discover_antibodies(
                    target, num_per_modality, constraints
                )
            elif modality in ["sirna", "aso", "mrna", "aptamer", "rna"]:
                task = self._discover_rna_drugs(
                    target, num_per_modality, modality, constraints
                )
            else:
                logger.warning(f"Unknown modality: {modality}")
                continue

            tasks.append((modality, task))

        # Run discovery in parallel
        for modality, task in tasks:
            try:
                molecules = await task
                results[modality] = molecules
                logger.info(f"Discovered {len(molecules)} {modality} candidates")
            except Exception as e:
                logger.error(f"Error in {modality} discovery: {e}")
                results[modality] = []

        return results

    async def _discover_small_molecules(
        self,
        target: Target,
        count: int,
        constraints: Optional[Dict[str, Any]]
    ) -> List[SmallMolecule]:
        """Discover small molecule candidates."""
        config = GenerationConfig(num_molecules=count)

        # Apply constraints
        if constraints:
            if "max_mw" in constraints:
                config.max_mw = constraints["max_mw"]
            if "max_logp" in constraints:
                config.max_logp = constraints["max_logp"]

        binding_site = target.primary_binding_site
        molecules = await self.small_molecule_gen.generate_molecules(
            target, binding_site, config
        )

        return molecules

    async def _discover_peptides(
        self,
        target: Target,
        count: int,
        constraints: Optional[Dict[str, Any]]
    ) -> List[Peptide]:
        """Discover peptide candidates."""
        config = PeptideDesignConfig(num_peptides=count)

        # Apply constraints
        if constraints:
            if "max_length" in constraints:
                config.max_length = constraints["max_length"]
            if "require_cyclic" in constraints:
                config.allow_cyclic = constraints["require_cyclic"]
            if "require_cpp" in constraints:
                config.require_cell_penetrating = constraints["require_cpp"]

        binding_site = target.primary_binding_site
        peptides = await self.peptide_gen.generate_peptides(
            target, binding_site, config
        )

        return peptides

    async def _discover_antibodies(
        self,
        target: Target,
        count: int,
        constraints: Optional[Dict[str, Any]]
    ) -> List[Antibody]:
        """Discover antibody candidates."""
        config = AntibodyDesignConfig(num_candidates=count)

        # Apply constraints
        if constraints:
            if "isotype" in constraints:
                config.isotype = constraints["isotype"]
            if "format" in constraints:
                config.format = constraints["format"]
            if "require_adcc" in constraints:
                config.require_adcc = constraints["require_adcc"]

        antibodies = await self.antibody_gen.generate_antibodies(target, config=config)

        return antibodies

    async def _discover_rna_drugs(
        self,
        target: Target,
        count: int,
        rna_type: str,
        constraints: Optional[Dict[str, Any]]
    ) -> List[RNADrug]:
        """Discover RNA drug candidates."""
        if rna_type == "rna":
            rna_type = "sirna"  # Default to siRNA

        config = RNADesignConfig(rna_type=rna_type, num_candidates=count)

        # Apply constraints
        if constraints:
            if "delivery_system" in constraints:
                config.delivery_system = constraints["delivery_system"]

        target_mrna = target.sequence if target.target_type.value == "rna" else None
        rna_drugs = await self.rna_gen.generate_rna_drugs(
            target, target_mrna, config
        )

        return rna_drugs

    async def optimize_leads(
        self,
        molecules: List[Molecule],
        target: Target,
        optimization_goals: Dict[str, Any]
    ) -> List[Molecule]:
        """
        Optimize lead molecules.

        Args:
            molecules: Lead molecules to optimize
            target: Target protein
            optimization_goals: Properties to optimize

        Returns:
            Optimized molecules
        """
        logger.info(f"Optimizing {len(molecules)} lead molecules")

        optimized = []

        for mol in molecules:
            if isinstance(mol, SmallMolecule):
                variants = await self.small_molecule_gen.optimize_molecule(
                    mol, target, optimization_goals
                )
                optimized.extend(variants)
            elif isinstance(mol, Peptide):
                variants = await self.peptide_gen.optimize_peptide(
                    mol, optimization_goals
                )
                optimized.extend(variants)
            elif isinstance(mol, Antibody):
                variants = await self.antibody_gen.optimize_antibody(
                    mol, optimization_goals
                )
                optimized.extend(variants)

        return optimized

    def generate_discovery_report(
        self,
        results: Dict[str, List[Molecule]]
    ) -> List[MoleculeDiscoveryResult]:
        """Generate discovery results for each modality."""
        reports = []

        for modality, molecules in results.items():
            # Get top candidates
            top_candidates = sorted(
                molecules,
                key=lambda m: m.overall_score,
                reverse=True
            )[:10]

            report = MoleculeDiscoveryResult(
                modality=modality,
                molecules_generated=len(molecules),
                molecules_passing_filters=len([m for m in molecules if m.overall_score > 0.5]),
                top_candidates=[m.molecule_id for m in top_candidates],
                screening_report=self._format_screening_report(modality, molecules),
            )
            reports.append(report)

        return reports

    def _format_screening_report(
        self,
        modality: str,
        molecules: List[Molecule]
    ) -> str:
        """Format screening report for a modality."""
        if not molecules:
            return f"No molecules generated for {modality}"

        scores = [m.overall_score for m in molecules]
        avg_score = sum(scores) / len(scores)
        max_score = max(scores)

        report = f"""
=== {modality.upper()} Discovery Report ===

Total candidates: {len(molecules)}
Average score: {avg_score:.3f}
Best score: {max_score:.3f}

Top 5 candidates:
"""
        for i, mol in enumerate(sorted(molecules, key=lambda m: m.overall_score, reverse=True)[:5]):
            report += f"  {i+1}. {mol.name} (score: {mol.overall_score:.3f})\n"

        return report

    async def rank_molecules(
        self,
        molecules: Dict[str, List[Molecule]],
        weights: Optional[Dict[str, float]] = None
    ) -> List[Molecule]:
        """
        Rank all molecules across modalities.

        Args:
            molecules: Dictionary of molecules by modality
            weights: Scoring weights

        Returns:
            Ranked list of all molecules
        """
        all_molecules = []
        for modality_molecules in molecules.values():
            all_molecules.extend(modality_molecules)

        # Apply weights and calculate final scores
        if weights:
            for mol in all_molecules:
                mol.calculate_overall_score(weights)

        # Sort by overall score
        all_molecules.sort(key=lambda m: m.overall_score, reverse=True)

        return all_molecules
