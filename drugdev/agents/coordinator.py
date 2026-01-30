"""
Main coordinator agent for drug development pipeline.

Orchestrates the entire drug development workflow using specialized sub-agents.
"""

import logging
from typing import Dict, List, Optional, Any
from datetime import datetime
import asyncio

from drugdev.config import DrugDevConfig
from drugdev.models.project import DrugProject, ProjectPhase, PipelineStatus
from drugdev.models.target import Target, TargetType
from drugdev.models.molecule import Molecule
from drugdev.modules.target_analysis import TargetAnalyzer
from drugdev.modules.molecule_discovery import MoleculeDiscovery
from drugdev.modules.admet import ADMETPredictor
from drugdev.modules.pcc import PCCEvaluator
from drugdev.modules.ind import INDGenerator

logger = logging.getLogger(__name__)


class DrugDevCoordinator:
    """
    Main coordinator for end-to-end drug development pipeline.

    This agent orchestrates the entire workflow:
    1. Target analysis and validation
    2. Molecule discovery across modalities
    3. ADMET prediction and filtering
    4. PCC selection and optimization
    5. IND document preparation

    Can be used as:
    - Fully autonomous pipeline
    - Interactive assistant
    - Step-by-step workflow
    """

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize coordinator with configuration."""
        self.config = config or DrugDevConfig.from_env()

        # Initialize modules
        self.target_analyzer = TargetAnalyzer(self.config)
        self.molecule_discovery = MoleculeDiscovery(self.config)
        self.admet_predictor = ADMETPredictor(self.config)
        self.pcc_evaluator = PCCEvaluator(self.config)
        self.ind_generator = INDGenerator(self.config)

        # Current project
        self.project: Optional[DrugProject] = None

        # Pipeline state
        self.current_target: Optional[Target] = None
        self.discovered_molecules: Dict[str, List[Molecule]] = {}
        self.pcc_molecule: Optional[Molecule] = None

    async def run_full_pipeline(
        self,
        target_sequence: str,
        gene_symbol: str,
        target_name: str,
        indication: str,
        therapeutic_area: str,
        modalities: Optional[List[str]] = None,
        constraints: Optional[Dict[str, Any]] = None
    ) -> DrugProject:
        """
        Run complete drug development pipeline.

        Args:
            target_sequence: Amino acid sequence
            gene_symbol: Gene symbol (e.g., EGFR)
            target_name: Full target name
            indication: Disease indication
            therapeutic_area: Therapeutic area
            modalities: Drug modalities to explore
            constraints: PK/safety constraints

        Returns:
            DrugProject with complete results
        """
        if modalities is None:
            modalities = ["small_molecule"]

        # Create project
        self.project = DrugProject(
            name=f"{gene_symbol} Drug Discovery",
            therapeutic_area=therapeutic_area,
            indication=indication,
            target_gene_symbol=gene_symbol,
            target_name=target_name,
            target_sequence=target_sequence,
            preferred_modalities=modalities,
            pk_constraints=constraints.get("pk", {}) if constraints else {},
            safety_constraints=constraints.get("safety", {}) if constraints else {},
        )

        self.project.update_status(PipelineStatus.RUNNING)

        try:
            # Step 1: Target Analysis
            logger.info("=" * 60)
            logger.info("PHASE 1: TARGET ANALYSIS")
            logger.info("=" * 60)

            await self._run_target_analysis(
                target_sequence, gene_symbol, target_name
            )

            # Step 2: Molecule Discovery
            logger.info("=" * 60)
            logger.info("PHASE 2: MOLECULE DISCOVERY")
            logger.info("=" * 60)

            await self._run_molecule_discovery(modalities, constraints)

            # Step 3: ADMET Prediction
            logger.info("=" * 60)
            logger.info("PHASE 3: ADMET PREDICTION")
            logger.info("=" * 60)

            await self._run_admet_prediction()

            # Step 4: PCC Selection
            logger.info("=" * 60)
            logger.info("PHASE 4: PCC SELECTION")
            logger.info("=" * 60)

            await self._run_pcc_selection()

            # Step 5: IND Preparation
            logger.info("=" * 60)
            logger.info("PHASE 5: IND PREPARATION")
            logger.info("=" * 60)

            await self._run_ind_preparation()

            # Complete
            self.project.update_status(PipelineStatus.COMPLETED)
            logger.info("=" * 60)
            logger.info("PIPELINE COMPLETED SUCCESSFULLY")
            logger.info("=" * 60)

        except Exception as e:
            logger.error(f"Pipeline failed: {e}")
            self.project.update_status(PipelineStatus.FAILED)
            self.project.log_event("error", str(e))
            raise

        # Save project
        self.project.save()

        return self.project

    async def _run_target_analysis(
        self,
        sequence: str,
        gene_symbol: str,
        target_name: str
    ) -> None:
        """Run target analysis phase."""
        self.project.update_phase(ProjectPhase.TARGET_VALIDATION)

        # Analyze target
        self.current_target = await self.target_analyzer.analyze_target(
            sequence=sequence,
            gene_symbol=gene_symbol,
            target_name=target_name,
            target_type=TargetType.PROTEIN,
        )

        # Generate report
        result = self.target_analyzer.generate_analysis_report(self.current_target)
        result.completed_at = datetime.now()
        self.project.set_target_analysis(result)

        logger.info(f"Target analysis complete:")
        logger.info(f"  - Structure: {'Available' if self.current_target.primary_structure else 'N/A'}")
        logger.info(f"  - Binding sites: {len(self.current_target.binding_sites)}")
        logger.info(f"  - Druggability: {self.current_target.druggability.value}")
        logger.info(f"  - Recommended modalities: {result.recommended_modalities}")

    async def _run_molecule_discovery(
        self,
        modalities: List[str],
        constraints: Optional[Dict[str, Any]]
    ) -> None:
        """Run molecule discovery phase."""
        self.project.update_phase(ProjectPhase.HIT_DISCOVERY)

        # Discover molecules for each modality
        self.discovered_molecules = await self.molecule_discovery.discover_molecules(
            target=self.current_target,
            modalities=modalities,
            num_per_modality=100,
            constraints=constraints,
        )

        # Generate reports
        reports = self.molecule_discovery.generate_discovery_report(self.discovered_molecules)
        for report in reports:
            report.completed_at = datetime.now()
            self.project.add_molecule_discovery_result(report)

        # Store molecules in project
        for modality, molecules in self.discovered_molecules.items():
            for mol in molecules:
                self.project.add_molecule(mol.to_dict())

        total_molecules = sum(len(mols) for mols in self.discovered_molecules.values())
        logger.info(f"Molecule discovery complete:")
        logger.info(f"  - Total molecules: {total_molecules}")
        for modality, mols in self.discovered_molecules.items():
            logger.info(f"  - {modality}: {len(mols)} candidates")

    async def _run_admet_prediction(self) -> None:
        """Run ADMET prediction phase."""
        self.project.update_phase(ProjectPhase.LEAD_OPTIMIZATION)

        # Flatten all molecules
        all_molecules = []
        for modality_molecules in self.discovered_molecules.values():
            all_molecules.extend(modality_molecules)

        # Run ADMET predictions
        logger.info(f"Running ADMET predictions for {len(all_molecules)} molecules...")
        reports = await self.admet_predictor.batch_predict(all_molecules)

        # Filter by safety
        passing, failing = await self.admet_predictor.check_safety_thresholds(all_molecules)

        logger.info(f"ADMET prediction complete:")
        logger.info(f"  - Predictions completed: {len(reports)}")
        logger.info(f"  - Passing safety: {len(passing)}")
        logger.info(f"  - Failing safety: {len(failing)}")

        # Update discovered molecules with passing ones
        self.discovered_molecules = {"filtered": passing}

    async def _run_pcc_selection(self) -> None:
        """Run PCC selection phase."""
        self.project.update_phase(ProjectPhase.PCC_SELECTION)

        # Get all passing molecules
        all_molecules = []
        for modality_molecules in self.discovered_molecules.values():
            all_molecules.extend(modality_molecules)

        if not all_molecules:
            logger.warning("No molecules available for PCC selection")
            return

        # Evaluate candidates
        scorecards, pcc_result = await self.pcc_evaluator.evaluate_candidates(
            molecules=all_molecules,
            target=self.current_target,
        )

        pcc_result.selected_at = datetime.now()
        self.project.set_pcc(pcc_result)

        # Find PCC molecule
        if pcc_result.pcc_molecule_id:
            for mol in all_molecules:
                if mol.molecule_id == pcc_result.pcc_molecule_id:
                    self.pcc_molecule = mol
                    break

        logger.info(f"PCC selection complete:")
        logger.info(f"  - PCC: {pcc_result.pcc_molecule_id}")
        logger.info(f"  - Score: {pcc_result.overall_score:.1f}")
        logger.info(f"  - Backups: {pcc_result.backup_molecules}")

        # Print comparison report
        comparison = await self.pcc_evaluator.compare_candidates(scorecards)
        logger.info("\n" + comparison)

    async def _run_ind_preparation(self) -> None:
        """Run IND preparation phase."""
        self.project.update_phase(ProjectPhase.IND_PREPARATION)

        if not self.pcc_molecule:
            logger.warning("No PCC molecule selected - using first available")
            for modality_molecules in self.discovered_molecules.values():
                if modality_molecules:
                    self.pcc_molecule = modality_molecules[0]
                    break

        if not self.pcc_molecule:
            logger.error("No molecules available for IND preparation")
            return

        # Generate IND package
        ind_result = await self.ind_generator.generate_ind_package(
            project=self.project,
            molecule=self.pcc_molecule,
            target=self.current_target,
        )

        self.project.set_ind_result(ind_result)

        logger.info(f"IND preparation complete:")
        logger.info(f"  - Documents: {len(ind_result.documents_generated)}")
        logger.info(f"  - Output: {ind_result.output_path}")

    async def analyze_target(
        self,
        sequence: str,
        gene_symbol: str,
        target_name: str,
        uniprot_id: Optional[str] = None
    ) -> Target:
        """
        Standalone target analysis.

        Args:
            sequence: Amino acid sequence
            gene_symbol: Gene symbol
            target_name: Target name
            uniprot_id: Optional UniProt ID

        Returns:
            Analyzed Target object
        """
        target = await self.target_analyzer.analyze_target(
            sequence=sequence,
            gene_symbol=gene_symbol,
            target_name=target_name,
            uniprot_id=uniprot_id,
        )
        self.current_target = target
        return target

    async def discover_molecules_for_target(
        self,
        target: Target,
        modalities: List[str],
        num_per_modality: int = 100
    ) -> Dict[str, List[Molecule]]:
        """
        Standalone molecule discovery.

        Args:
            target: Target to design molecules for
            modalities: Modalities to explore
            num_per_modality: Number of molecules per modality

        Returns:
            Dictionary of molecules by modality
        """
        molecules = await self.molecule_discovery.discover_molecules(
            target=target,
            modalities=modalities,
            num_per_modality=num_per_modality,
        )
        self.discovered_molecules = molecules
        return molecules

    async def predict_admet_for_molecules(
        self,
        molecules: List[Molecule]
    ) -> List[Any]:
        """
        Standalone ADMET prediction.

        Args:
            molecules: Molecules to evaluate

        Returns:
            List of ADMET reports
        """
        return await self.admet_predictor.batch_predict(molecules)

    async def select_pcc(
        self,
        molecules: List[Molecule],
        target: Target
    ) -> Any:
        """
        Standalone PCC selection.

        Args:
            molecules: Candidate molecules
            target: Drug target

        Returns:
            PCC selection result
        """
        scorecards, result = await self.pcc_evaluator.evaluate_candidates(
            molecules=molecules,
            target=target,
        )
        return result

    async def generate_ind(
        self,
        project: DrugProject,
        molecule: Molecule,
        target: Target
    ) -> Any:
        """
        Standalone IND generation.

        Args:
            project: Drug project
            molecule: PCC molecule
            target: Drug target

        Returns:
            IND generation result
        """
        return await self.ind_generator.generate_ind_package(
            project=project,
            molecule=molecule,
            target=target,
        )

    def get_pipeline_summary(self) -> str:
        """Get summary of pipeline execution."""
        if not self.project:
            return "No project initialized"

        return self.project.get_summary()

    def create_project(
        self,
        name: str,
        indication: str,
        therapeutic_area: str,
        target_gene: Optional[str] = None
    ) -> DrugProject:
        """Create new drug development project."""
        self.project = DrugProject(
            name=name,
            indication=indication,
            therapeutic_area=therapeutic_area,
            target_gene_symbol=target_gene,
        )
        return self.project

    def load_project(self, path: str) -> DrugProject:
        """Load existing project."""
        self.project = DrugProject.load(path)
        return self.project

    def save_project(self, path: Optional[str] = None) -> str:
        """Save current project."""
        if not self.project:
            raise ValueError("No project to save")
        return self.project.save(path)
