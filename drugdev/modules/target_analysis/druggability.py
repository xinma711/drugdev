"""
Druggability assessment for biological targets.

Evaluates whether a target is amenable to modulation by different drug modalities.
"""

import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any, Tuple
import asyncio

from drugdev.models.target import Target, BindingSite, DruggabilityLevel

logger = logging.getLogger(__name__)


@dataclass
class DruggabilityReport:
    """Comprehensive druggability assessment report."""
    target_id: str
    overall_level: DruggabilityLevel
    overall_score: float  # 0-1

    # Per-modality scores
    small_molecule_score: float = 0.0
    peptide_score: float = 0.0
    antibody_score: float = 0.0
    rna_score: float = 0.0
    protac_score: float = 0.0

    # Component scores
    structure_quality: float = 0.0
    binding_site_quality: float = 0.0
    disease_relevance: float = 0.0
    safety_profile: float = 0.0
    competitive_landscape: float = 0.0

    # Recommendations
    recommended_modalities: List[str] = None
    challenges: List[str] = None
    opportunities: List[str] = None

    def __post_init__(self):
        if self.recommended_modalities is None:
            self.recommended_modalities = []
        if self.challenges is None:
            self.challenges = []
        if self.opportunities is None:
            self.opportunities = []

    def to_dict(self) -> Dict[str, Any]:
        return {
            "target_id": self.target_id,
            "overall_level": self.overall_level.value,
            "overall_score": self.overall_score,
            "modality_scores": {
                "small_molecule": self.small_molecule_score,
                "peptide": self.peptide_score,
                "antibody": self.antibody_score,
                "rna": self.rna_score,
                "protac": self.protac_score,
            },
            "component_scores": {
                "structure_quality": self.structure_quality,
                "binding_site_quality": self.binding_site_quality,
                "disease_relevance": self.disease_relevance,
                "safety_profile": self.safety_profile,
                "competitive_landscape": self.competitive_landscape,
            },
            "recommended_modalities": self.recommended_modalities,
            "challenges": self.challenges,
            "opportunities": self.opportunities,
        }


class DruggabilityAssessor:
    """
    Assesses druggability of biological targets.

    Considers:
    - Structural features (binding sites, protein class)
    - Target validation level
    - Disease relevance
    - Safety considerations
    - Existing drugs and competition
    """

    # Druggable protein families
    HIGHLY_DRUGGABLE_FAMILIES = [
        "kinase", "gpcr", "nuclear_receptor", "ion_channel",
        "protease", "phosphatase", "transporter"
    ]

    # Challenging target classes
    CHALLENGING_TARGETS = [
        "transcription_factor", "protein_protein_interaction",
        "intrinsically_disordered", "scaffold_protein"
    ]

    def __init__(self):
        """Initialize druggability assessor."""
        self._known_drugs_db: Dict[str, List[str]] = {}  # UniProt -> drug names
        self._essential_genes: set = set()

    async def assess_druggability(
        self,
        target: Target,
        include_modality_analysis: bool = True
    ) -> DruggabilityReport:
        """
        Comprehensive druggability assessment for a target.

        Args:
            target: Target object with structure and binding site info
            include_modality_analysis: Whether to analyze each modality

        Returns:
            DruggabilityReport with detailed assessment
        """
        # Assess each component
        structure_score = self._assess_structure_quality(target)
        binding_site_score = self._assess_binding_sites(target)
        disease_score = self._assess_disease_relevance(target)
        safety_score = self._assess_safety_profile(target)
        competitive_score = self._assess_competitive_landscape(target)

        # Calculate overall score
        weights = {
            "structure": 0.25,
            "binding_site": 0.30,
            "disease": 0.20,
            "safety": 0.15,
            "competitive": 0.10,
        }

        overall_score = (
            weights["structure"] * structure_score +
            weights["binding_site"] * binding_site_score +
            weights["disease"] * disease_score +
            weights["safety"] * safety_score +
            weights["competitive"] * competitive_score
        )

        # Determine level
        if overall_score >= 0.7:
            level = DruggabilityLevel.HIGH
        elif overall_score >= 0.5:
            level = DruggabilityLevel.MEDIUM
        elif overall_score >= 0.3:
            level = DruggabilityLevel.LOW
        else:
            level = DruggabilityLevel.UNDRUGGABLE

        # Modality-specific assessment
        modality_scores = {}
        if include_modality_analysis:
            modality_scores = self._assess_modalities(target, binding_site_score)

        # Generate recommendations
        recommended, challenges, opportunities = self._generate_recommendations(
            target, overall_score, modality_scores
        )

        report = DruggabilityReport(
            target_id=target.target_id,
            overall_level=level,
            overall_score=overall_score,
            small_molecule_score=modality_scores.get("small_molecule", 0),
            peptide_score=modality_scores.get("peptide", 0),
            antibody_score=modality_scores.get("antibody", 0),
            rna_score=modality_scores.get("rna", 0),
            protac_score=modality_scores.get("protac", 0),
            structure_quality=structure_score,
            binding_site_quality=binding_site_score,
            disease_relevance=disease_score,
            safety_profile=safety_score,
            competitive_landscape=competitive_score,
            recommended_modalities=recommended,
            challenges=challenges,
            opportunities=opportunities,
        )

        # Update target
        target.set_druggability(level, overall_score, challenges)

        logger.info(f"Druggability assessment for {target.name}: "
                   f"{level.value} (score: {overall_score:.2f})")

        return report

    def _assess_structure_quality(self, target: Target) -> float:
        """Assess quality of available structural information."""
        score = 0.0

        if not target.structures:
            return 0.2  # Base score for sequence-only

        best_structure = target.best_structure
        if not best_structure:
            return 0.2

        # Experimental structure bonus
        if best_structure.method != "predicted":
            score += 0.4
            # High resolution bonus
            if best_structure.resolution and best_structure.resolution < 2.5:
                score += 0.2
            elif best_structure.resolution and best_structure.resolution < 3.0:
                score += 0.1
        else:
            # Predicted structure
            if best_structure.plddt_score:
                if best_structure.plddt_score > 90:
                    score += 0.35
                elif best_structure.plddt_score > 70:
                    score += 0.25
                elif best_structure.plddt_score > 50:
                    score += 0.15

        # Multiple structures bonus
        if len(target.structures) > 3:
            score += 0.1

        # Ligand-bound structure bonus
        # Would check for HETATM records in real implementation
        score += 0.1

        return min(1.0, score)

    def _assess_binding_sites(self, target: Target) -> float:
        """Assess quality and druggability of binding sites."""
        if not target.binding_sites:
            return 0.3  # Default score when no sites identified

        # Get best binding site
        best_site = target.primary_binding_site
        if not best_site:
            return 0.3

        score = best_site.druggability_score

        # Bonus for multiple good sites (allosteric opportunities)
        good_sites = [s for s in target.binding_sites if s.druggability_score > 0.5]
        if len(good_sites) > 1:
            score += 0.1

        # Penalty for very large or small sites
        if best_site.volume < 200 or best_site.volume > 2000:
            score -= 0.1

        return max(0, min(1.0, score))

    def _assess_disease_relevance(self, target: Target) -> float:
        """Assess disease relevance and validation level."""
        score = 0.5  # Default moderate relevance

        # Disease associations
        if target.disease_associations:
            score += min(0.2, len(target.disease_associations) * 0.05)

        # Pathway involvement
        if target.pathways:
            score += min(0.1, len(target.pathways) * 0.02)

        # Expression in disease tissue
        if target.disease_expression:
            max_expr = max(target.disease_expression.values())
            if max_expr > 2:  # 2-fold overexpression
                score += 0.1

        # Known drug target bonus
        if target.known_drugs:
            score += 0.2

        return min(1.0, score)

    def _assess_safety_profile(self, target: Target) -> float:
        """Assess safety considerations."""
        score = 0.8  # Start optimistic

        # Essential gene penalty
        if target.essential_gene:
            score -= 0.3

        # Off-target concerns
        if target.off_target_concerns:
            score -= min(0.2, len(target.off_target_concerns) * 0.05)

        # Ubiquitous expression penalty
        if target.tissue_expression:
            # Many tissues with high expression
            high_expr_tissues = sum(1 for v in target.tissue_expression.values() if v > 0.5)
            if high_expr_tissues > 20:
                score -= 0.2

        return max(0, score)

    def _assess_competitive_landscape(self, target: Target) -> float:
        """Assess competitive landscape and IP opportunities."""
        score = 0.5  # Neutral default

        if target.known_drugs:
            # Validated target, but competitive
            if len(target.known_drugs) > 3:
                score = 0.3  # Crowded space
            else:
                score = 0.6  # Validated, still room

        if not target.known_drugs and not target.known_inhibitors:
            score = 0.7  # Novel target, IP opportunity

        return score

    def _assess_modalities(
        self,
        target: Target,
        binding_site_score: float
    ) -> Dict[str, float]:
        """Assess suitability for different drug modalities."""
        scores = {}

        # Small molecule
        sm_score = binding_site_score
        if target.target_type.value in ["kinase", "protease", "gpcr"]:
            sm_score += 0.2
        scores["small_molecule"] = min(1.0, sm_score)

        # Peptide
        pep_score = 0.5
        if target.target_type.value in ["receptor", "gpcr", "protein_protein"]:
            pep_score = 0.7
        # Large binding site good for peptides
        if target.primary_binding_site and target.primary_binding_site.volume > 500:
            pep_score += 0.1
        scores["peptide"] = min(1.0, pep_score)

        # Antibody
        ab_score = 0.3  # Default low (intracellular targets)
        # Check if likely extracellular/membrane
        if target.target_type.value in ["receptor", "gpcr", "ion_channel"]:
            ab_score = 0.8
        scores["antibody"] = ab_score

        # RNA (siRNA/ASO)
        rna_score = 0.5
        if target.target_type.value in ["transcription_factor", "scaffold_protein"]:
            rna_score = 0.8  # Good for undruggable targets
        scores["rna"] = rna_score

        # PROTAC
        protac_score = binding_site_score * 0.8
        if target.target_type.value == "kinase":
            protac_score = 0.8
        scores["protac"] = min(1.0, protac_score)

        return scores

    def _generate_recommendations(
        self,
        target: Target,
        overall_score: float,
        modality_scores: Dict[str, float]
    ) -> Tuple[List[str], List[str], List[str]]:
        """Generate recommendations, challenges, and opportunities."""
        recommended = []
        challenges = []
        opportunities = []

        # Recommend modalities above threshold
        for modality, score in modality_scores.items():
            if score >= 0.6:
                recommended.append(modality)

        if not recommended:
            recommended = ["rna"]  # Default to RNA for difficult targets

        # Identify challenges
        if overall_score < 0.5:
            challenges.append("Low overall druggability score")

        if not target.structures or target.best_structure is None:
            challenges.append("Limited structural information")

        if not target.binding_sites:
            challenges.append("No clear binding sites identified")

        if target.essential_gene:
            challenges.append("Essential gene - narrow therapeutic window expected")

        if target.off_target_concerns:
            challenges.append(f"Off-target risks: {', '.join(target.off_target_concerns[:3])}")

        if target.known_drugs and len(target.known_drugs) > 3:
            challenges.append("Crowded competitive landscape")

        # Identify opportunities
        if not target.known_drugs:
            opportunities.append("First-in-class opportunity")

        allosteric_sites = [s for s in target.binding_sites
                          if s.pocket_type == "allosteric" and s.druggability_score > 0.5]
        if allosteric_sites:
            opportunities.append("Allosteric modulation possible")

        if modality_scores.get("protac", 0) > 0.6:
            opportunities.append("PROTAC degradation strategy viable")

        if target.disease_associations:
            opportunities.append("Strong disease validation")

        return recommended, challenges, opportunities

    async def compare_targets(
        self,
        targets: List[Target]
    ) -> List[Tuple[Target, DruggabilityReport]]:
        """
        Compare druggability across multiple targets.

        Useful for target prioritization.
        """
        results = []
        for target in targets:
            report = await self.assess_druggability(target)
            results.append((target, report))

        # Sort by overall score
        results.sort(key=lambda x: x[1].overall_score, reverse=True)

        return results
