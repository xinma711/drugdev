"""
PCC optimization module.

Multi-objective optimization for preclinical candidate selection.
"""

import logging
from typing import Dict, List, Optional, Any, Tuple
import asyncio
import random

from drugdev.models.molecule import Molecule
from drugdev.models.target import Target
from drugdev.modules.pcc.evaluator import PCCEvaluator, PCCCriteria, PCCScoreCard

logger = logging.getLogger(__name__)


class PCCOptimizer:
    """
    Multi-objective optimizer for PCC selection.

    Uses Pareto optimization to find candidates that balance
    multiple objectives (efficacy, safety, PK, etc.).
    """

    def __init__(self, evaluator: Optional[PCCEvaluator] = None):
        """Initialize optimizer."""
        self.evaluator = evaluator or PCCEvaluator()

    async def optimize(
        self,
        molecules: List[Molecule],
        target: Target,
        criteria: Optional[PCCCriteria] = None,
        objectives: Optional[List[str]] = None
    ) -> List[Molecule]:
        """
        Optimize molecule set for PCC selection.

        Args:
            molecules: Candidate molecules
            target: Drug target
            criteria: PCC selection criteria
            objectives: Objectives to optimize

        Returns:
            Pareto-optimal molecules
        """
        if objectives is None:
            objectives = ["efficacy", "safety", "pk"]

        logger.info(f"Optimizing {len(molecules)} molecules for objectives: {objectives}")

        # Evaluate all molecules
        scorecards, _ = await self.evaluator.evaluate_candidates(
            molecules, target, criteria
        )

        # Find Pareto front
        pareto_front = self._find_pareto_front(scorecards, objectives)

        # Map back to molecules
        pareto_ids = {sc.molecule_id for sc in pareto_front}
        pareto_molecules = [m for m in molecules if m.molecule_id in pareto_ids]

        logger.info(f"Found {len(pareto_molecules)} Pareto-optimal candidates")

        return pareto_molecules

    def _find_pareto_front(
        self,
        scorecards: List[PCCScoreCard],
        objectives: List[str]
    ) -> List[PCCScoreCard]:
        """Find Pareto-optimal scorecards."""
        # Map objectives to scorecard attributes
        objective_map = {
            "efficacy": "efficacy_score",
            "selectivity": "selectivity_score",
            "safety": "safety_score",
            "pk": "pk_score",
            "synthesis": "synthesis_score",
            "ip": "ip_score",
        }

        def dominates(a: PCCScoreCard, b: PCCScoreCard) -> bool:
            """Check if a dominates b (a is better in all objectives)."""
            dominated = False
            equal = True

            for obj in objectives:
                attr = objective_map.get(obj, obj)
                a_val = getattr(a, attr, 0)
                b_val = getattr(b, attr, 0)

                if a_val < b_val:
                    return False  # a is worse in at least one objective
                if a_val > b_val:
                    dominated = True
                    equal = False

            return dominated and not equal

        # Find non-dominated solutions
        pareto_front = []
        for sc in scorecards:
            is_dominated = False
            for other in scorecards:
                if sc != other and dominates(other, sc):
                    is_dominated = True
                    break
            if not is_dominated:
                pareto_front.append(sc)

        return pareto_front

    async def suggest_improvements(
        self,
        molecule: Molecule,
        scorecard: PCCScoreCard,
        target: Target
    ) -> List[Dict[str, Any]]:
        """
        Suggest improvements for a candidate molecule.

        Args:
            molecule: Molecule to improve
            scorecard: Current evaluation scorecard
            target: Drug target

        Returns:
            List of improvement suggestions
        """
        suggestions = []

        # Efficacy improvements
        if scorecard.efficacy_score < 70:
            suggestions.append({
                "category": "efficacy",
                "priority": "high" if scorecard.efficacy_score < 50 else "medium",
                "suggestion": "Optimize binding interactions through structure-based design",
                "details": [
                    "Add H-bond donors/acceptors complementary to binding site",
                    "Optimize hydrophobic contacts",
                    "Consider fragment growing/merging strategies",
                ],
            })

        # Safety improvements
        if scorecard.safety_score < 70:
            admet = molecule.admet
            suggestions.append({
                "category": "safety",
                "priority": "high",
                "suggestion": "Address safety liabilities",
                "details": [
                    "Remove structural alerts if present",
                    "Reduce lipophilicity to improve hERG margin" if admet.herg_inhibition and admet.herg_inhibition < 30 else "",
                    "Consider pro-drug strategy to avoid metabolic activation",
                ],
            })

        # PK improvements
        if scorecard.pk_score < 70:
            admet = molecule.admet
            details = []

            if admet.oral_bioavailability and admet.oral_bioavailability < 0.3:
                details.append("Reduce molecular weight and polar surface area")
                details.append("Consider salt forms to improve solubility")

            if admet.clearance and admet.clearance > 50:
                details.append("Block metabolic soft spots")
                details.append("Add fluorine at metabolically labile positions")

            suggestions.append({
                "category": "pk",
                "priority": "medium",
                "suggestion": "Improve pharmacokinetic properties",
                "details": details,
            })

        # Synthesis improvements
        if scorecard.synthesis_score < 60:
            suggestions.append({
                "category": "synthesis",
                "priority": "medium",
                "suggestion": "Simplify synthetic route",
                "details": [
                    "Replace complex heterocycles with simpler alternatives",
                    "Consider bioisosteric replacements",
                    "Evaluate commercial availability of key intermediates",
                ],
            })

        return suggestions

    async def rank_by_developability(
        self,
        molecules: List[Molecule],
        scorecards: List[PCCScoreCard]
    ) -> List[Tuple[Molecule, float]]:
        """
        Rank molecules by overall developability.

        Returns molecules sorted by developability score.
        """
        # Create scorecard lookup
        scorecard_map = {sc.molecule_id: sc for sc in scorecards}

        # Calculate developability score
        ranked = []
        for mol in molecules:
            sc = scorecard_map.get(mol.molecule_id)
            if sc:
                # Developability emphasizes safety and synthesis
                dev_score = (
                    sc.safety_score * 0.3 +
                    sc.pk_score * 0.25 +
                    sc.synthesis_score * 0.25 +
                    sc.efficacy_score * 0.2
                )
                ranked.append((mol, dev_score))

        ranked.sort(key=lambda x: x[1], reverse=True)
        return ranked
