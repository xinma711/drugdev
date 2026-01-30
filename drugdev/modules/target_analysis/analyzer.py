"""
Main target analyzer that orchestrates all target analysis components.
"""

import logging
from typing import Dict, List, Optional, Any
import asyncio

from drugdev.models.target import Target, TargetType, ProteinStructure, BindingSite
from drugdev.models.project import TargetAnalysisResult
from drugdev.modules.target_analysis.alphafold import AlphaFoldClient
from drugdev.modules.target_analysis.binding_site import BindingSitePredictor
from drugdev.modules.target_analysis.druggability import DruggabilityAssessor, DruggabilityReport
from drugdev.config import DrugDevConfig

logger = logging.getLogger(__name__)


class TargetAnalyzer:
    """
    Comprehensive target analysis pipeline.

    Orchestrates:
    1. Sequence validation and annotation
    2. Structure prediction/retrieval
    3. Binding site identification
    4. Druggability assessment
    5. Modality recommendation
    """

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize target analyzer with configuration."""
        self.config = config or DrugDevConfig()
        self.alphafold_client = AlphaFoldClient(self.config.alphafold)
        self.binding_site_predictor = BindingSitePredictor()
        self.druggability_assessor = DruggabilityAssessor()

    async def analyze_target(
        self,
        sequence: str,
        gene_symbol: str,
        target_name: str,
        target_type: TargetType = TargetType.PROTEIN,
        uniprot_id: Optional[str] = None,
        organism: str = "Homo sapiens",
        predict_structure: bool = True,
        find_binding_sites: bool = True,
        assess_druggability: bool = True
    ) -> Target:
        """
        Perform comprehensive target analysis.

        Args:
            sequence: Amino acid sequence
            gene_symbol: Gene symbol (e.g., EGFR)
            target_name: Full target name
            target_type: Type of biological target
            uniprot_id: Optional UniProt accession
            organism: Target organism
            predict_structure: Whether to predict/fetch structure
            find_binding_sites: Whether to identify binding sites
            assess_druggability: Whether to assess druggability

        Returns:
            Target object with complete analysis
        """
        logger.info(f"Starting analysis for target: {target_name} ({gene_symbol})")

        # Create target object
        target = Target(
            target_id="",  # Will be auto-generated
            name=target_name,
            gene_symbol=gene_symbol,
            target_type=target_type,
            organism=organism,
            sequence=sequence,
            uniprot_id=uniprot_id,
        )

        # Step 1: Fetch/predict structure
        if predict_structure:
            logger.info("Predicting/fetching protein structure...")
            structure = await self._get_structure(target)
            if structure:
                target.add_structure(structure)
                target.primary_structure = structure
                logger.info(f"Structure obtained: {structure.source}, "
                           f"confidence: {structure.plddt_score:.1f}")

        # Step 2: Identify binding sites
        if find_binding_sites and target.primary_structure:
            logger.info("Identifying binding sites...")
            binding_sites = await self._identify_binding_sites(target)
            for site in binding_sites:
                target.add_binding_site(site)
            logger.info(f"Identified {len(binding_sites)} binding sites")

        # Step 3: Assess druggability
        if assess_druggability:
            logger.info("Assessing druggability...")
            report = await self.druggability_assessor.assess_druggability(target)
            logger.info(f"Druggability: {target.druggability.value} "
                       f"(score: {target.druggability_score:.2f})")

        return target

    async def _get_structure(self, target: Target) -> Optional[ProteinStructure]:
        """Get protein structure from DB or prediction."""
        async with self.alphafold_client as client:
            structure = await client.predict_structure(
                sequence=target.sequence,
                uniprot_id=target.uniprot_id,
                prefer_db=True
            )
            return structure

    async def _identify_binding_sites(self, target: Target) -> List[BindingSite]:
        """Identify binding sites on target structure."""
        if not target.primary_structure:
            return []

        sites = await self.binding_site_predictor.predict_binding_sites(
            target.primary_structure,
            max_sites=10,
            include_allosteric=True
        )
        return sites

    async def analyze_from_uniprot(
        self,
        uniprot_id: str,
        target_type: Optional[TargetType] = None
    ) -> Target:
        """
        Analyze target starting from UniProt ID.

        Fetches sequence and annotations from UniProt.
        """
        logger.info(f"Fetching UniProt data for {uniprot_id}")

        # Fetch UniProt data (simplified - would use real API)
        sequence, annotations = await self._fetch_uniprot(uniprot_id)

        # Infer target type from annotations
        if target_type is None:
            target_type = self._infer_target_type(annotations)

        target = await self.analyze_target(
            sequence=sequence,
            gene_symbol=annotations.get("gene", uniprot_id),
            target_name=annotations.get("name", f"Protein {uniprot_id}"),
            target_type=target_type,
            uniprot_id=uniprot_id,
            organism=annotations.get("organism", "Homo sapiens"),
        )

        # Add UniProt annotations
        target.pathways = annotations.get("pathways", [])
        target.disease_associations = annotations.get("diseases", [])

        return target

    async def _fetch_uniprot(
        self,
        uniprot_id: str
    ) -> tuple[str, Dict[str, Any]]:
        """Fetch data from UniProt API."""
        # Simplified implementation - would use aiohttp for real API
        # For now, return placeholder data
        annotations = {
            "gene": uniprot_id.split("_")[0] if "_" in uniprot_id else "UNKNOWN",
            "name": f"Protein {uniprot_id}",
            "organism": "Homo sapiens",
            "pathways": [],
            "diseases": [],
        }

        # Placeholder sequence
        sequence = "M" + "A" * 299  # 300 AA placeholder

        return sequence, annotations

    def _infer_target_type(self, annotations: Dict[str, Any]) -> TargetType:
        """Infer target type from UniProt annotations."""
        keywords = annotations.get("keywords", [])
        name = annotations.get("name", "").lower()

        if "kinase" in name:
            return TargetType.KINASE
        elif "receptor" in name:
            if "g-protein" in name or "gpcr" in name:
                return TargetType.GPCR
            return TargetType.RECEPTOR
        elif "channel" in name:
            return TargetType.ION_CHANNEL
        elif "protease" in name or "peptidase" in name:
            return TargetType.PROTEASE
        elif "transporter" in name:
            return TargetType.TRANSPORTER

        return TargetType.PROTEIN

    async def batch_analyze(
        self,
        targets: List[Dict[str, Any]],
        max_concurrent: int = 3
    ) -> List[Target]:
        """
        Analyze multiple targets in parallel.

        Args:
            targets: List of target specifications
            max_concurrent: Maximum concurrent analyses

        Returns:
            List of analyzed Target objects
        """
        semaphore = asyncio.Semaphore(max_concurrent)
        results = []

        async def analyze_one(spec: Dict[str, Any]) -> Target:
            async with semaphore:
                if "uniprot_id" in spec and "sequence" not in spec:
                    return await self.analyze_from_uniprot(spec["uniprot_id"])
                else:
                    return await self.analyze_target(**spec)

        tasks = [analyze_one(spec) for spec in targets]
        results = await asyncio.gather(*tasks, return_exceptions=True)

        # Filter out failures
        valid_results = []
        for i, result in enumerate(results):
            if isinstance(result, Exception):
                logger.error(f"Failed to analyze target {i}: {result}")
            else:
                valid_results.append(result)

        return valid_results

    def generate_analysis_report(self, target: Target) -> TargetAnalysisResult:
        """Generate a structured analysis report for a target."""
        # Determine recommended modalities
        recommended_modalities = []
        if target.druggability_score > 0.6:
            recommended_modalities.append("small_molecule")
        if target.target_type in [TargetType.RECEPTOR, TargetType.GPCR]:
            recommended_modalities.append("antibody")
        if target.druggability_score < 0.4:
            recommended_modalities.append("rna")
        recommended_modalities.append("peptide")  # Usually an option

        # Generate text report
        report_text = self._format_report(target)

        return TargetAnalysisResult(
            target_id=target.target_id,
            structure_prediction_completed=target.primary_structure is not None,
            binding_sites_identified=len(target.binding_sites),
            druggability_assessment=target.druggability.value,
            druggability_score=target.druggability_score,
            recommended_modalities=recommended_modalities,
            analysis_report=report_text,
        )

    def _format_report(self, target: Target) -> str:
        """Format target analysis as text report."""
        report = f"""
=== Target Analysis Report ===
Target: {target.name} ({target.gene_symbol})
UniProt ID: {target.uniprot_id or 'N/A'}
Type: {target.target_type.value}
Organism: {target.organism}
Sequence Length: {target.sequence_length} amino acids

--- Structure Analysis ---
{"Structure available: Yes" if target.primary_structure else "Structure available: No"}
"""
        if target.primary_structure:
            s = target.primary_structure
            report += f"""
  Source: {s.source}
  Method: {s.method}
  Confidence (pLDDT): {s.plddt_score:.1f if s.plddt_score else 'N/A'}
  Resolution: {s.resolution if s.resolution else 'N/A'} Å
"""

        report += f"""
--- Binding Sites ({len(target.binding_sites)} identified) ---
"""
        for i, site in enumerate(target.binding_sites[:5]):
            report += f"""
  Site {i+1}: {site.name}
    Type: {site.pocket_type}
    Volume: {site.volume:.0f} Å³
    Druggability Score: {site.druggability_score:.2f}
    Key residues: {', '.join(site.residues[:5])}
"""

        report += f"""
--- Druggability Assessment ---
Overall Level: {target.druggability.value.upper()}
Overall Score: {target.druggability_score:.2f}

Considerations:
"""
        for reason in target.druggability_reasons:
            report += f"  - {reason}\n"

        if target.known_drugs:
            report += f"""
--- Known Drugs ---
{', '.join(target.known_drugs[:5])}
"""

        return report
