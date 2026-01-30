"""
Main ADMET prediction orchestrator.

Integrates predictions for:
- Absorption
- Distribution
- Metabolism
- Excretion
- Toxicity
"""

import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any, Tuple
import asyncio

from drugdev.models.molecule import (
    Molecule, SmallMolecule, Peptide, Antibody, RNADrug,
    ADMETProfile, PKProfile, PDProfile
)
from drugdev.modules.admet.toxicity import ToxicityPredictor
from drugdev.modules.admet.pharmacokinetics import PKPredictor
from drugdev.modules.admet.pharmacodynamics import PDPredictor
from drugdev.config import DrugDevConfig, ADMETConfig

logger = logging.getLogger(__name__)


@dataclass
class ADMETReport:
    """Comprehensive ADMET assessment report."""
    molecule_id: str
    molecule_type: str

    # Summary scores
    overall_score: float
    absorption_score: float
    distribution_score: float
    metabolism_score: float
    excretion_score: float
    toxicity_score: float

    # Risk assessment
    risk_level: str  # low, medium, high
    safety_concerns: List[str]
    pk_concerns: List[str]

    # Recommendations
    recommendations: List[str]

    # Raw predictions
    admet_profile: ADMETProfile
    pk_profile: PKProfile
    pd_profile: PDProfile

    def to_dict(self) -> Dict[str, Any]:
        return {
            "molecule_id": self.molecule_id,
            "molecule_type": self.molecule_type,
            "overall_score": self.overall_score,
            "absorption_score": self.absorption_score,
            "distribution_score": self.distribution_score,
            "metabolism_score": self.metabolism_score,
            "excretion_score": self.excretion_score,
            "toxicity_score": self.toxicity_score,
            "risk_level": self.risk_level,
            "safety_concerns": self.safety_concerns,
            "pk_concerns": self.pk_concerns,
            "recommendations": self.recommendations,
            "admet_profile": self.admet_profile.to_dict(),
            "pk_profile": self.pk_profile.to_dict(),
            "pd_profile": self.pd_profile.to_dict(),
        }


class ADMETPredictor:
    """
    Main ADMET prediction engine.

    Integrates multiple prediction models and databases:
    - Toxicity: ProTox-III, Derek Nexus, AMES prediction
    - ADME: ADMETLab, pkCSM, SwissADME
    - PK/PD: Population PK modeling, allometric scaling
    """

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize ADMET predictor."""
        self.config = config or DrugDevConfig()
        self.admet_config = self.config.admet
        self.toxicity_predictor = ToxicityPredictor(self.admet_config)
        self.pk_predictor = PKPredictor(self.admet_config)
        self.pd_predictor = PDPredictor(self.admet_config)

    async def predict_admet(
        self,
        molecule: Molecule,
        include_toxicity: bool = True,
        include_pk: bool = True,
        include_pd: bool = True
    ) -> ADMETReport:
        """
        Comprehensive ADMET prediction for a molecule.

        Args:
            molecule: Molecule to evaluate
            include_toxicity: Include toxicity predictions
            include_pk: Include PK predictions
            include_pd: Include PD predictions

        Returns:
            ADMETReport with all predictions
        """
        logger.info(f"Predicting ADMET for {molecule.name}")

        # Run predictions in parallel
        tasks = []

        if include_toxicity:
            tasks.append(("toxicity", self.toxicity_predictor.predict(molecule)))
        if include_pk:
            tasks.append(("pk", self.pk_predictor.predict(molecule)))
        if include_pd:
            tasks.append(("pd", self.pd_predictor.predict(molecule)))

        # Execute predictions
        results = {}
        for name, task in tasks:
            try:
                results[name] = await task
            except Exception as e:
                logger.error(f"Error in {name} prediction: {e}")
                results[name] = None

        # Combine results
        admet_profile = ADMETProfile()
        pk_profile = PKProfile()
        pd_profile = PDProfile()

        if results.get("toxicity"):
            admet_profile = results["toxicity"]
        if results.get("pk"):
            pk_profile = results["pk"]
        if results.get("pd"):
            pd_profile = results["pd"]

        # Calculate component scores
        scores = self._calculate_scores(admet_profile, pk_profile, pd_profile, molecule)

        # Identify concerns
        safety_concerns = self._identify_safety_concerns(admet_profile)
        pk_concerns = self._identify_pk_concerns(admet_profile, pk_profile)

        # Determine risk level
        risk_level = self._assess_risk_level(scores, safety_concerns)

        # Generate recommendations
        recommendations = self._generate_recommendations(
            molecule, admet_profile, pk_profile, safety_concerns, pk_concerns
        )

        # Update molecule profiles
        molecule.admet = admet_profile
        molecule.pk = pk_profile
        molecule.pd = pd_profile
        molecule.safety_score = scores["toxicity"]
        molecule.pk_score = (scores["absorption"] + scores["distribution"] +
                            scores["metabolism"] + scores["excretion"]) / 4

        report = ADMETReport(
            molecule_id=molecule.molecule_id,
            molecule_type=molecule.molecule_type.value,
            overall_score=scores["overall"],
            absorption_score=scores["absorption"],
            distribution_score=scores["distribution"],
            metabolism_score=scores["metabolism"],
            excretion_score=scores["excretion"],
            toxicity_score=scores["toxicity"],
            risk_level=risk_level,
            safety_concerns=safety_concerns,
            pk_concerns=pk_concerns,
            recommendations=recommendations,
            admet_profile=admet_profile,
            pk_profile=pk_profile,
            pd_profile=pd_profile,
        )

        logger.info(f"ADMET prediction complete: {risk_level} risk, "
                   f"score={scores['overall']:.2f}")

        return report

    async def batch_predict(
        self,
        molecules: List[Molecule],
        max_concurrent: int = 10
    ) -> List[ADMETReport]:
        """
        Batch ADMET prediction for multiple molecules.

        Args:
            molecules: List of molecules to evaluate
            max_concurrent: Maximum concurrent predictions

        Returns:
            List of ADMET reports
        """
        semaphore = asyncio.Semaphore(max_concurrent)
        results = []

        async def predict_one(mol: Molecule) -> ADMETReport:
            async with semaphore:
                return await self.predict_admet(mol)

        tasks = [predict_one(mol) for mol in molecules]
        results = await asyncio.gather(*tasks, return_exceptions=True)

        # Filter out failures
        valid_results = []
        for i, result in enumerate(results):
            if isinstance(result, Exception):
                logger.error(f"ADMET prediction failed for molecule {i}: {result}")
            else:
                valid_results.append(result)

        return valid_results

    def _calculate_scores(
        self,
        admet: ADMETProfile,
        pk: PKProfile,
        pd: PDProfile,
        molecule: Molecule
    ) -> Dict[str, float]:
        """Calculate component ADMET scores."""
        scores = {}

        # Absorption score
        absorption = 0.5
        if admet.oral_bioavailability is not None:
            absorption = min(1.0, admet.oral_bioavailability)
        if admet.caco2_permeability is not None and admet.caco2_permeability > 100:
            absorption += 0.2
        scores["absorption"] = min(1.0, absorption)

        # Distribution score
        distribution = 0.5
        if admet.plasma_protein_binding is not None:
            # Moderate binding is good
            if 0.3 <= admet.plasma_protein_binding <= 0.95:
                distribution = 0.8
        if admet.vd is not None:
            if 0.5 <= admet.vd <= 5:
                distribution += 0.2
        scores["distribution"] = min(1.0, distribution)

        # Metabolism score
        metabolism = 0.7
        if admet.metabolic_stability is not None:
            if admet.metabolic_stability > 60:  # >60 min half-life
                metabolism = 0.9
            elif admet.metabolic_stability < 15:
                metabolism = 0.4
        # CYP inhibition penalty
        if admet.cyp_inhibition:
            for cyp, ic50 in admet.cyp_inhibition.items():
                if ic50 < 10:  # Strong inhibition
                    metabolism -= 0.1
        scores["metabolism"] = max(0, min(1.0, metabolism))

        # Excretion score
        excretion = 0.6
        if admet.clearance is not None:
            if 10 <= admet.clearance <= 100:
                excretion = 0.8
            elif admet.clearance > 200:
                excretion = 0.3
        if admet.half_life is not None:
            if 2 <= admet.half_life <= 24:
                excretion += 0.2
        scores["excretion"] = min(1.0, excretion)

        # Toxicity score (1.0 = safe)
        toxicity = 1.0
        if admet.ames_mutagenicity is not None:
            toxicity -= admet.ames_mutagenicity * 0.3
        if admet.herg_inhibition is not None and admet.herg_inhibition < 10:
            toxicity -= 0.2
        if admet.hepatotoxicity is not None:
            toxicity -= admet.hepatotoxicity * 0.2
        if admet.cardiotoxicity is not None:
            toxicity -= admet.cardiotoxicity * 0.2
        scores["toxicity"] = max(0, toxicity)

        # Overall score
        weights = {
            "absorption": 0.15,
            "distribution": 0.15,
            "metabolism": 0.15,
            "excretion": 0.15,
            "toxicity": 0.40,
        }
        scores["overall"] = sum(scores[k] * weights[k] for k in weights)

        return scores

    def _identify_safety_concerns(self, admet: ADMETProfile) -> List[str]:
        """Identify safety concerns from ADMET profile."""
        concerns = []

        if admet.ames_mutagenicity is not None and admet.ames_mutagenicity > 0.5:
            concerns.append(f"High mutagenicity risk (Ames: {admet.ames_mutagenicity:.0%})")

        if admet.herg_inhibition is not None and admet.herg_inhibition < 10:
            concerns.append(f"hERG inhibition (IC50: {admet.herg_inhibition:.1f} μM) - cardiac risk")

        if admet.hepatotoxicity is not None and admet.hepatotoxicity > 0.5:
            concerns.append(f"Hepatotoxicity risk ({admet.hepatotoxicity:.0%})")

        if admet.cardiotoxicity is not None and admet.cardiotoxicity > 0.5:
            concerns.append(f"Cardiotoxicity risk ({admet.cardiotoxicity:.0%})")

        if admet.skin_sensitization is not None and admet.skin_sensitization > 0.5:
            concerns.append("Potential skin sensitizer")

        if admet.carcinogenicity is not None and admet.carcinogenicity > 0.5:
            concerns.append("Carcinogenicity concern")

        return concerns

    def _identify_pk_concerns(
        self,
        admet: ADMETProfile,
        pk: PKProfile
    ) -> List[str]:
        """Identify PK concerns."""
        concerns = []

        if admet.oral_bioavailability is not None and admet.oral_bioavailability < 0.2:
            concerns.append("Low oral bioavailability")

        if admet.clearance is not None and admet.clearance > 200:
            concerns.append("High clearance - may require frequent dosing")

        if admet.half_life is not None and admet.half_life < 2:
            concerns.append("Short half-life (<2 hours)")

        if admet.half_life is not None and admet.half_life > 48:
            concerns.append("Long half-life (>48 hours) - accumulation risk")

        if admet.plasma_protein_binding is not None and admet.plasma_protein_binding > 0.99:
            concerns.append("Very high plasma protein binding (>99%)")

        # CYP inhibition concerns
        if admet.cyp_inhibition:
            strong_inhibitors = [cyp for cyp, ic50 in admet.cyp_inhibition.items() if ic50 < 1]
            if strong_inhibitors:
                concerns.append(f"Strong CYP inhibitor: {', '.join(strong_inhibitors)}")

        return concerns

    def _assess_risk_level(
        self,
        scores: Dict[str, float],
        safety_concerns: List[str]
    ) -> str:
        """Assess overall risk level."""
        if len(safety_concerns) >= 3 or scores["toxicity"] < 0.4:
            return "high"
        elif len(safety_concerns) >= 1 or scores["toxicity"] < 0.6:
            return "medium"
        else:
            return "low"

    def _generate_recommendations(
        self,
        molecule: Molecule,
        admet: ADMETProfile,
        pk: PKProfile,
        safety_concerns: List[str],
        pk_concerns: List[str]
    ) -> List[str]:
        """Generate optimization recommendations."""
        recommendations = []

        # Safety recommendations
        if "mutagenicity" in str(safety_concerns).lower():
            recommendations.append("Consider structural modifications to remove genotoxic alerts")

        if "herg" in str(safety_concerns).lower():
            recommendations.append("Reduce basicity or add polarity to decrease hERG liability")

        if "hepatotoxicity" in str(safety_concerns).lower():
            recommendations.append("Evaluate reactive metabolite formation")

        # PK recommendations
        if "low oral bioavailability" in str(pk_concerns).lower():
            recommendations.append("Consider prodrug strategy or alternative formulation")
            if isinstance(molecule, SmallMolecule) and molecule.logp > 3:
                recommendations.append("Reduce lipophilicity to improve solubility")

        if "high clearance" in str(pk_concerns).lower():
            recommendations.append("Block metabolic soft spots to improve stability")

        if "short half-life" in str(pk_concerns).lower():
            recommendations.append("Consider extended-release formulation")

        # General recommendations
        if not recommendations:
            recommendations.append("ADMET profile is acceptable - proceed to advanced studies")

        return recommendations

    async def check_safety_thresholds(
        self,
        molecules: List[Molecule],
        thresholds: Optional[Dict[str, float]] = None
    ) -> Tuple[List[Molecule], List[Molecule]]:
        """
        Filter molecules based on safety thresholds.

        Returns:
            Tuple of (passing_molecules, failing_molecules)
        """
        if thresholds is None:
            thresholds = {
                "max_ames": self.admet_config.max_ames_probability,
                "min_herg_ic50": self.admet_config.max_herg_ic50,
                "min_bioavailability": self.admet_config.min_bioavailability,
                "max_clearance": self.admet_config.max_clearance,
            }

        passing = []
        failing = []

        for mol in molecules:
            passed = True
            admet = mol.admet

            if admet.ames_mutagenicity is not None:
                if admet.ames_mutagenicity > thresholds.get("max_ames", 0.5):
                    passed = False

            if admet.herg_inhibition is not None:
                if admet.herg_inhibition < thresholds.get("min_herg_ic50", 10):
                    passed = False

            if admet.oral_bioavailability is not None:
                if admet.oral_bioavailability < thresholds.get("min_bioavailability", 0.3):
                    passed = False

            if admet.clearance is not None:
                if admet.clearance > thresholds.get("max_clearance", 100):
                    passed = False

            if passed:
                passing.append(mol)
            else:
                failing.append(mol)

        logger.info(f"Safety filtering: {len(passing)} passed, {len(failing)} failed")
        return passing, failing
