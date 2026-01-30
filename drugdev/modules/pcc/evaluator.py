"""
PCC (Preclinical Candidate) evaluator.

Comprehensive evaluation and selection of preclinical candidates.
"""

import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any, Tuple
import asyncio

from drugdev.models.molecule import Molecule, DevelopmentStage
from drugdev.models.target import Target
from drugdev.models.project import PCCResult
from drugdev.config import DrugDevConfig, PCCConfig

logger = logging.getLogger(__name__)


@dataclass
class PCCCriteria:
    """Criteria for PCC selection."""
    # Efficacy
    min_potency_nm: float = 100.0
    min_selectivity_fold: float = 100.0
    min_efficacy_score: float = 0.6

    # Safety
    min_safety_score: float = 0.6
    max_ames_probability: float = 0.3
    min_herg_ic50: float = 10.0  # μM

    # PK
    min_bioavailability: float = 0.2
    max_clearance: float = 100.0  # mL/min/kg
    min_half_life: float = 2.0  # hours

    # Chemistry
    min_synthesis_score: float = 0.4
    max_synthesis_steps: int = 10

    # IP
    require_novel_scaffold: bool = False


@dataclass
class PCCScoreCard:
    """Detailed scorecard for PCC evaluation."""
    molecule_id: str
    molecule_name: str

    # Component scores (0-100)
    efficacy_score: float = 0.0
    selectivity_score: float = 0.0
    safety_score: float = 0.0
    pk_score: float = 0.0
    synthesis_score: float = 0.0
    ip_score: float = 0.0

    # Weighted total
    total_score: float = 0.0

    # Pass/Fail status
    passes_criteria: bool = False
    failing_criteria: List[str] = None

    # Ranking
    rank: int = 0

    def __post_init__(self):
        if self.failing_criteria is None:
            self.failing_criteria = []

    def to_dict(self) -> Dict[str, Any]:
        return {
            "molecule_id": self.molecule_id,
            "molecule_name": self.molecule_name,
            "scores": {
                "efficacy": self.efficacy_score,
                "selectivity": self.selectivity_score,
                "safety": self.safety_score,
                "pk": self.pk_score,
                "synthesis": self.synthesis_score,
                "ip": self.ip_score,
            },
            "total_score": self.total_score,
            "passes_criteria": self.passes_criteria,
            "failing_criteria": self.failing_criteria,
            "rank": self.rank,
        }


class PCCEvaluator:
    """
    Evaluates and ranks molecules for PCC selection.

    Uses multi-criteria decision analysis (MCDA) with:
    - Efficacy weighting
    - Safety filtering
    - PK/PD assessment
    - Synthesis feasibility
    - IP landscape analysis
    """

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize PCC evaluator."""
        self.config = config or DrugDevConfig()
        self.pcc_config = self.config.pcc

    async def evaluate_candidates(
        self,
        molecules: List[Molecule],
        target: Target,
        criteria: Optional[PCCCriteria] = None
    ) -> Tuple[List[PCCScoreCard], PCCResult]:
        """
        Evaluate molecules for PCC selection.

        Args:
            molecules: Candidate molecules to evaluate
            target: Drug target
            criteria: Selection criteria

        Returns:
            Tuple of (scorecards, PCCResult)
        """
        if criteria is None:
            criteria = PCCCriteria()

        logger.info(f"Evaluating {len(molecules)} candidates for PCC selection")

        scorecards = []

        # Evaluate each molecule
        for mol in molecules:
            scorecard = await self._evaluate_molecule(mol, target, criteria)
            scorecards.append(scorecard)

        # Rank molecules
        scorecards = self._rank_molecules(scorecards)

        # Select PCC and backups
        passing = [sc for sc in scorecards if sc.passes_criteria]

        if passing:
            pcc = passing[0]
            backups = [sc.molecule_id for sc in passing[1:4]]  # Top 3 backups

            result = PCCResult(
                pcc_molecule_id=pcc.molecule_id,
                backup_molecules=backups,
                overall_score=pcc.total_score,
                selection_criteria={
                    "efficacy": pcc.efficacy_score,
                    "selectivity": pcc.selectivity_score,
                    "safety": pcc.safety_score,
                    "pk": pcc.pk_score,
                    "synthesis": pcc.synthesis_score,
                    "ip": pcc.ip_score,
                },
                rationale=self._generate_rationale(pcc, target),
            )

            logger.info(f"PCC selected: {pcc.molecule_name} (score: {pcc.total_score:.1f})")
        else:
            # No candidates pass - select best despite failures
            best = scorecards[0] if scorecards else None
            result = PCCResult(
                pcc_molecule_id=best.molecule_id if best else "",
                backup_molecules=[],
                overall_score=best.total_score if best else 0,
                rationale="No candidates fully meet PCC criteria - best available selected",
            )
            logger.warning("No candidates fully meet PCC criteria")

        return scorecards, result

    async def _evaluate_molecule(
        self,
        molecule: Molecule,
        target: Target,
        criteria: PCCCriteria
    ) -> PCCScoreCard:
        """Evaluate a single molecule."""
        scorecard = PCCScoreCard(
            molecule_id=molecule.molecule_id,
            molecule_name=molecule.name,
        )

        # Efficacy score
        scorecard.efficacy_score = self._score_efficacy(molecule, criteria)

        # Selectivity score
        scorecard.selectivity_score = self._score_selectivity(molecule, criteria)

        # Safety score
        scorecard.safety_score = self._score_safety(molecule, criteria)

        # PK score
        scorecard.pk_score = self._score_pk(molecule, criteria)

        # Synthesis score
        scorecard.synthesis_score = self._score_synthesis(molecule, criteria)

        # IP score
        scorecard.ip_score = self._score_ip(molecule, criteria)

        # Calculate weighted total
        weights = {
            "efficacy": self.pcc_config.weight_efficacy,
            "selectivity": self.pcc_config.weight_selectivity,
            "safety": 0.20,  # Part of ADMET
            "pk": self.pcc_config.weight_pk,
            "synthesis": self.pcc_config.weight_synthesis,
            "ip": self.pcc_config.weight_ip,
        }

        # Normalize weights
        total_weight = sum(weights.values())
        weights = {k: v / total_weight for k, v in weights.items()}

        scorecard.total_score = (
            weights["efficacy"] * scorecard.efficacy_score +
            weights["selectivity"] * scorecard.selectivity_score +
            weights["safety"] * scorecard.safety_score +
            weights["pk"] * scorecard.pk_score +
            weights["synthesis"] * scorecard.synthesis_score +
            weights["ip"] * scorecard.ip_score
        )

        # Check pass/fail criteria
        scorecard.passes_criteria, scorecard.failing_criteria = \
            self._check_criteria(molecule, criteria)

        return scorecard

    def _score_efficacy(self, molecule: Molecule, criteria: PCCCriteria) -> float:
        """Score molecule efficacy."""
        score = molecule.efficacy_score * 100

        # Bonus for potency
        if molecule.pk.ic50 and molecule.pk.ic50 < criteria.min_potency_nm:
            score += 10
        elif molecule.pk.ic50 and molecule.pk.ic50 < criteria.min_potency_nm * 10:
            score += 5

        return min(100, max(0, score))

    def _score_selectivity(self, molecule: Molecule, criteria: PCCCriteria) -> float:
        """Score molecule selectivity."""
        score = 50  # Base

        if molecule.pd.selectivity_panel:
            min_selectivity = min(molecule.pd.selectivity_panel.values())
            if min_selectivity > criteria.min_selectivity_fold:
                score = 80
            elif min_selectivity > criteria.min_selectivity_fold / 2:
                score = 60

        if not molecule.pd.off_targets:
            score += 20

        return min(100, max(0, score))

    def _score_safety(self, molecule: Molecule, criteria: PCCCriteria) -> float:
        """Score molecule safety."""
        score = molecule.safety_score * 100

        admet = molecule.admet
        if admet:
            # Ames
            if admet.ames_mutagenicity is not None:
                if admet.ames_mutagenicity < criteria.max_ames_probability:
                    score += 10
                else:
                    score -= 20

            # hERG
            if admet.herg_inhibition is not None:
                if admet.herg_inhibition > criteria.min_herg_ic50:
                    score += 10
                else:
                    score -= 30

        return min(100, max(0, score))

    def _score_pk(self, molecule: Molecule, criteria: PCCCriteria) -> float:
        """Score molecule PK."""
        score = molecule.pk_score * 100

        admet = molecule.admet
        if admet:
            # Bioavailability
            if admet.oral_bioavailability is not None:
                if admet.oral_bioavailability > criteria.min_bioavailability:
                    score += 10

            # Clearance
            if admet.clearance is not None:
                if admet.clearance < criteria.max_clearance:
                    score += 10

            # Half-life
            if admet.half_life is not None:
                if admet.half_life > criteria.min_half_life:
                    score += 10

        return min(100, max(0, score))

    def _score_synthesis(self, molecule: Molecule, criteria: PCCCriteria) -> float:
        """Score synthesis feasibility."""
        score = molecule.synthesis_score * 100

        # Adjust based on SA score if available
        if hasattr(molecule, 'sa_score'):
            if molecule.sa_score < 3:
                score += 20
            elif molecule.sa_score > 6:
                score -= 20

        return min(100, max(0, score))

    def _score_ip(self, molecule: Molecule, criteria: PCCCriteria) -> float:
        """Score IP position."""
        score = molecule.ip_score * 100 if molecule.ip_score else 50

        # Novel scaffolds get bonus
        if criteria.require_novel_scaffold:
            if molecule.source in ["denovo_generation", "scaffold_hopping"]:
                score += 20

        return min(100, max(0, score))

    def _check_criteria(
        self,
        molecule: Molecule,
        criteria: PCCCriteria
    ) -> Tuple[bool, List[str]]:
        """Check if molecule passes all PCC criteria."""
        failures = []
        admet = molecule.admet

        # Efficacy
        if molecule.efficacy_score < criteria.min_efficacy_score:
            failures.append(f"Efficacy score {molecule.efficacy_score:.2f} < {criteria.min_efficacy_score}")

        # Safety
        if molecule.safety_score < criteria.min_safety_score:
            failures.append(f"Safety score {molecule.safety_score:.2f} < {criteria.min_safety_score}")

        if admet:
            if admet.ames_mutagenicity and admet.ames_mutagenicity > criteria.max_ames_probability:
                failures.append(f"Ames probability {admet.ames_mutagenicity:.0%} > {criteria.max_ames_probability:.0%}")

            if admet.herg_inhibition and admet.herg_inhibition < criteria.min_herg_ic50:
                failures.append(f"hERG IC50 {admet.herg_inhibition:.1f} μM < {criteria.min_herg_ic50} μM")

            if admet.oral_bioavailability and admet.oral_bioavailability < criteria.min_bioavailability:
                failures.append(f"Bioavailability {admet.oral_bioavailability:.0%} < {criteria.min_bioavailability:.0%}")

            if admet.clearance and admet.clearance > criteria.max_clearance:
                failures.append(f"Clearance {admet.clearance:.0f} > {criteria.max_clearance} mL/min/kg")

        passes = len(failures) == 0
        return passes, failures

    def _rank_molecules(self, scorecards: List[PCCScoreCard]) -> List[PCCScoreCard]:
        """Rank molecules by total score."""
        # Primary sort by passes_criteria (True first), then by total_score
        scorecards.sort(key=lambda x: (-x.passes_criteria, -x.total_score))

        for i, sc in enumerate(scorecards):
            sc.rank = i + 1

        return scorecards

    def _generate_rationale(self, scorecard: PCCScoreCard, target: Target) -> str:
        """Generate PCC selection rationale."""
        return f"""
PCC Selection Rationale for {scorecard.molecule_name}

Target: {target.name} ({target.gene_symbol})

Overall Score: {scorecard.total_score:.1f}/100

Key Strengths:
{self._list_strengths(scorecard)}

Component Scores:
- Efficacy: {scorecard.efficacy_score:.0f}/100
- Selectivity: {scorecard.selectivity_score:.0f}/100
- Safety: {scorecard.safety_score:.0f}/100
- PK: {scorecard.pk_score:.0f}/100
- Synthesis: {scorecard.synthesis_score:.0f}/100
- IP: {scorecard.ip_score:.0f}/100

Conclusion: This molecule represents the best overall candidate for
advancement to preclinical development based on the balanced assessment
of efficacy, safety, and developability criteria.
"""

    def _list_strengths(self, scorecard: PCCScoreCard) -> str:
        """List key strengths of a molecule."""
        strengths = []

        if scorecard.efficacy_score >= 70:
            strengths.append("- Strong target engagement")
        if scorecard.selectivity_score >= 70:
            strengths.append("- Excellent selectivity profile")
        if scorecard.safety_score >= 70:
            strengths.append("- Clean safety profile")
        if scorecard.pk_score >= 70:
            strengths.append("- Favorable pharmacokinetics")
        if scorecard.synthesis_score >= 70:
            strengths.append("- Straightforward synthesis")
        if scorecard.ip_score >= 70:
            strengths.append("- Strong IP position")

        return '\n'.join(strengths) if strengths else "- Balanced profile across criteria"

    async def compare_candidates(
        self,
        scorecards: List[PCCScoreCard]
    ) -> str:
        """Generate comparison report for top candidates."""
        report = "=== PCC Candidate Comparison ===\n\n"

        report += f"{'Rank':<5} {'Name':<20} {'Total':<8} {'Eff':<6} {'Sel':<6} {'Safe':<6} {'PK':<6} {'Pass':<6}\n"
        report += "-" * 70 + "\n"

        for sc in scorecards[:10]:
            pass_str = "Yes" if sc.passes_criteria else "No"
            report += f"{sc.rank:<5} {sc.molecule_name[:18]:<20} {sc.total_score:<8.1f} "
            report += f"{sc.efficacy_score:<6.0f} {sc.selectivity_score:<6.0f} "
            report += f"{sc.safety_score:<6.0f} {sc.pk_score:<6.0f} {pass_str:<6}\n"

        return report
