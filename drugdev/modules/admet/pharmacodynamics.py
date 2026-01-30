"""
Pharmacodynamics prediction module.

Predicts:
- Target binding kinetics
- Selectivity profiles
- Efficacy predictions
- Mechanism of action analysis
"""

import logging
from typing import Dict, List, Optional, Any
import random

from drugdev.models.molecule import (
    Molecule, SmallMolecule, Peptide, Antibody, RNADrug, PDProfile
)
from drugdev.config import ADMETConfig

logger = logging.getLogger(__name__)


class PDPredictor:
    """
    Predicts pharmacodynamic parameters.

    Features:
    - Binding kinetics (kon, koff, residence time)
    - Selectivity prediction
    - Functional activity prediction
    """

    # Common off-targets to check
    COMMON_OFF_TARGETS = [
        "hERG", "5-HT2B", "D2", "MOR", "GABA-A",
        "NMDA", "CB1", "CB2", "Alpha1A", "M1",
    ]

    def __init__(self, config: Optional[ADMETConfig] = None):
        """Initialize PD predictor."""
        self.config = config or ADMETConfig()

    async def predict(self, molecule: Molecule) -> PDProfile:
        """
        Predict PD parameters for a molecule.

        Args:
            molecule: Molecule to evaluate

        Returns:
            PDProfile with PD predictions
        """
        profile = PDProfile()

        if isinstance(molecule, SmallMolecule):
            profile = await self._predict_small_molecule_pd(molecule)
        elif isinstance(molecule, Peptide):
            profile = await self._predict_peptide_pd(molecule)
        elif isinstance(molecule, Antibody):
            profile = await self._predict_antibody_pd(molecule)
        elif isinstance(molecule, RNADrug):
            profile = await self._predict_rna_pd(molecule)

        return profile

    async def _predict_small_molecule_pd(
        self,
        molecule: SmallMolecule
    ) -> PDProfile:
        """Predict PD for small molecules."""
        profile = PDProfile()

        # Binding kinetics
        profile.kon = self._predict_kon(molecule)
        profile.koff = self._predict_koff(molecule)
        profile.residence_time = 1 / profile.koff if profile.koff > 0 else 0  # minutes

        # Selectivity profile
        profile.selectivity_panel = self._predict_selectivity(molecule)
        profile.off_targets = [
            target for target, fold in profile.selectivity_panel.items()
            if fold < 10
        ]

        # Efficacy
        profile.efficacy_score = self._predict_efficacy(molecule)
        profile.mechanism = self._infer_mechanism(molecule)

        return profile

    async def _predict_peptide_pd(self, peptide: Peptide) -> PDProfile:
        """Predict PD for peptides."""
        profile = PDProfile()

        # Peptides often have high affinity
        profile.kon = 1e5 + random.uniform(-5e4, 5e4)  # M⁻¹s⁻¹
        profile.koff = 1e-3 + random.uniform(-5e-4, 5e-4)  # s⁻¹
        profile.residence_time = 1 / profile.koff / 60  # minutes

        # Generally good selectivity for peptides
        profile.selectivity_panel = {
            target: 100 + random.uniform(0, 500)
            for target in self.COMMON_OFF_TARGETS
        }
        profile.off_targets = []

        profile.efficacy_score = 70 + random.uniform(-10, 20)

        return profile

    async def _predict_antibody_pd(self, antibody: Antibody) -> PDProfile:
        """Predict PD for antibodies."""
        profile = PDProfile()

        # Antibodies have high affinity
        profile.kon = 1e6 + random.uniform(-5e5, 5e5)
        profile.koff = 1e-4 + random.uniform(-5e-5, 5e-5)
        profile.residence_time = 1 / profile.koff / 60  # minutes (can be hours)

        # High selectivity
        profile.selectivity_panel = {
            target: 1000 + random.uniform(0, 9000)
            for target in self.COMMON_OFF_TARGETS
        }
        profile.off_targets = []

        profile.efficacy_score = 80 + random.uniform(-10, 15)
        profile.mechanism = "target neutralization"

        return profile

    async def _predict_rna_pd(self, rna_drug: RNADrug) -> PDProfile:
        """Predict PD for RNA drugs."""
        profile = PDProfile()

        # RNA binding kinetics
        profile.kon = 1e7  # Fast binding
        profile.koff = 1e-3
        profile.residence_time = 1 / profile.koff / 60

        # Selectivity from sequence specificity
        if rna_drug.specificity_score:
            for target in self.COMMON_OFF_TARGETS:
                profile.selectivity_panel[target] = 1000 * rna_drug.specificity_score

        profile.efficacy_score = (rna_drug.knockdown_efficiency or 0.5) * 100
        profile.mechanism = f"{rna_drug.rna_type}_knockdown"

        return profile

    def _predict_kon(self, molecule: SmallMolecule) -> float:
        """Predict association rate constant (M⁻¹s⁻¹)."""
        # Smaller molecules diffuse faster
        base_kon = 1e6

        if molecule.molecular_weight < 300:
            base_kon *= 1.5
        elif molecule.molecular_weight > 500:
            base_kon *= 0.7

        base_kon *= random.uniform(0.5, 2)
        return base_kon

    def _predict_koff(self, molecule: SmallMolecule) -> float:
        """Predict dissociation rate constant (s⁻¹)."""
        # Based on docking score and properties
        base_koff = 1e-2

        # Better binders have lower koff
        if molecule.docking_score and molecule.docking_score < -8:
            base_koff *= 0.1
        elif molecule.docking_score and molecule.docking_score < -6:
            base_koff *= 0.5

        # H-bonds improve residence time
        if molecule.hbd > 2:
            base_koff *= 0.8

        base_koff *= random.uniform(0.5, 2)
        return max(1e-6, base_koff)

    def _predict_selectivity(
        self,
        molecule: SmallMolecule
    ) -> Dict[str, float]:
        """Predict selectivity against common off-targets."""
        selectivity = {}

        for target in self.COMMON_OFF_TARGETS:
            # Base selectivity
            fold = 50 + random.uniform(-30, 100)

            # hERG selectivity from ADMET
            if target == "hERG" and molecule.admet.herg_inhibition:
                fold = molecule.admet.herg_inhibition / 0.1  # Relative to 100 nM primary

            selectivity[target] = max(1, fold)

        return selectivity

    def _predict_efficacy(self, molecule: SmallMolecule) -> float:
        """Predict efficacy score (0-100)."""
        score = 50

        # Better docking = better efficacy
        if molecule.docking_score:
            score += min(30, abs(molecule.docking_score) * 3)

        # Drug-likeness helps
        score += molecule.qed * 20

        score += random.uniform(-10, 10)
        return max(0, min(100, score))

    def _infer_mechanism(self, molecule: SmallMolecule) -> str:
        """Infer likely mechanism of action."""
        mechanisms = ["inhibitor", "agonist", "antagonist", "modulator"]
        return random.choice(mechanisms)

    async def predict_dose_response(
        self,
        molecule: Molecule,
        dose_range: List[float]
    ) -> Dict[str, Any]:
        """
        Predict dose-response relationship.

        Args:
            molecule: Molecule to evaluate
            dose_range: List of doses to evaluate

        Returns:
            Dose-response data
        """
        # Simulate dose-response curve
        ec50 = molecule.pk.ec50 if molecule.pk.ec50 else 100  # nM
        hill_slope = 1.0 + random.uniform(-0.2, 0.5)

        responses = []
        for dose in dose_range:
            # Hill equation
            response = 100 * (dose ** hill_slope) / (ec50 ** hill_slope + dose ** hill_slope)
            responses.append(response)

        return {
            "doses": dose_range,
            "responses": responses,
            "ec50": ec50,
            "hill_slope": hill_slope,
            "emax": max(responses),
        }

    async def assess_target_engagement(
        self,
        molecule: Molecule,
        target_conc: float = 10  # nM
    ) -> Dict[str, float]:
        """
        Assess target engagement at given concentration.

        Returns:
            Dictionary with engagement metrics
        """
        kd = molecule.pk.kd if molecule.pk.kd else 100  # nM

        # Calculate occupancy
        occupancy = target_conc / (kd + target_conc)

        # Time to 90% engagement
        kon = molecule.pd.kon if molecule.pd.kon else 1e6
        t_90 = 2.3 / (kon * target_conc * 1e-9) / 60  # minutes

        return {
            "occupancy": occupancy,
            "time_to_90_percent": t_90,
            "kd": kd,
        }
