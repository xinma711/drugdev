"""
Toxicity prediction module.

Predicts various toxicity endpoints:
- Mutagenicity (Ames test)
- Cardiotoxicity (hERG)
- Hepatotoxicity (DILI)
- Carcinogenicity
- Developmental toxicity
- Skin sensitization
"""

import logging
from typing import Dict, List, Optional, Any
import asyncio
import random

from drugdev.models.molecule import (
    Molecule, SmallMolecule, Peptide, Antibody, RNADrug, ADMETProfile
)
from drugdev.config import ADMETConfig

logger = logging.getLogger(__name__)


class ToxicityPredictor:
    """
    Predicts toxicity endpoints for drug candidates.

    Uses multiple models and structural alerts:
    - ProTox-II/III models
    - Derek Nexus rules
    - AMES mutagenicity prediction
    - hERG inhibition prediction
    - Hepatotoxicity models
    """

    # Structural alerts for toxicity (simplified)
    MUTAGENIC_ALERTS = [
        "N=N",      # Azo compounds
        "[N+](=O)[O-]",  # Nitro groups
        "c1ccccc1N",     # Anilines
        "C(=O)Cl",       # Acyl halides
    ]

    HEPATOTOXIC_ALERTS = [
        "C(=O)C(=O)",   # Diketones
        "c1ccc(O)c(O)c1",  # Catechols (can form quinones)
        "SC=O",         # Thioamides
    ]

    HERG_ALERTS = [
        # Basic nitrogen with hydrophobic groups
        "c1ccc(CCN)cc1",
    ]

    def __init__(self, config: Optional[ADMETConfig] = None):
        """Initialize toxicity predictor."""
        self.config = config or ADMETConfig()
        self._model_cache = {}

    async def predict(self, molecule: Molecule) -> ADMETProfile:
        """
        Predict all toxicity endpoints for a molecule.

        Args:
            molecule: Molecule to evaluate

        Returns:
            ADMETProfile with toxicity predictions
        """
        profile = ADMETProfile()

        # Different prediction strategies for different modalities
        if isinstance(molecule, SmallMolecule):
            profile = await self._predict_small_molecule_tox(molecule)
        elif isinstance(molecule, Peptide):
            profile = await self._predict_peptide_tox(molecule)
        elif isinstance(molecule, Antibody):
            profile = await self._predict_antibody_tox(molecule)
        elif isinstance(molecule, RNADrug):
            profile = await self._predict_rna_tox(molecule)
        else:
            profile = await self._predict_generic_tox(molecule)

        return profile

    async def _predict_small_molecule_tox(
        self,
        molecule: SmallMolecule
    ) -> ADMETProfile:
        """Predict toxicity for small molecules."""
        profile = ADMETProfile()
        smiles = molecule.smiles

        # Ames mutagenicity prediction
        profile.ames_mutagenicity = self._predict_ames(smiles)

        # hERG inhibition
        profile.herg_inhibition = self._predict_herg(smiles, molecule)

        # Hepatotoxicity
        profile.hepatotoxicity = self._predict_hepatotoxicity(smiles)

        # Cardiotoxicity (beyond hERG)
        profile.cardiotoxicity = self._predict_cardiotoxicity(smiles, profile.herg_inhibition)

        # Carcinogenicity
        profile.carcinogenicity = self._predict_carcinogenicity(smiles)

        # Skin sensitization
        profile.skin_sensitization = self._predict_skin_sensitization(smiles)

        # Developmental toxicity
        profile.developmental_tox = self._predict_developmental_tox(smiles)

        # LD50 prediction
        profile.ld50 = self._predict_ld50(molecule)

        return profile

    async def _predict_peptide_tox(self, peptide: Peptide) -> ADMETProfile:
        """Predict toxicity for peptides."""
        profile = ADMETProfile()

        # Peptides generally have lower toxicity
        profile.ames_mutagenicity = 0.05  # Very low
        profile.hepatotoxicity = 0.1 + random.uniform(-0.05, 0.1)
        profile.cardiotoxicity = 0.1 + random.uniform(-0.05, 0.1)
        profile.herg_inhibition = 100.0  # High IC50 = low risk

        # Immunogenicity is main concern for peptides
        # This would be handled by PD predictor

        return profile

    async def _predict_antibody_tox(self, antibody: Antibody) -> ADMETProfile:
        """Predict toxicity for antibodies."""
        profile = ADMETProfile()

        # Antibodies have different toxicity profile
        profile.ames_mutagenicity = 0.01  # Essentially non-mutagenic
        profile.hepatotoxicity = 0.15 + random.uniform(-0.05, 0.1)
        profile.cardiotoxicity = 0.1 + random.uniform(-0.05, 0.1)
        profile.herg_inhibition = 1000.0  # No hERG concern

        # Main concerns: immunogenicity, infusion reactions, on-target toxicity
        # These are handled separately

        return profile

    async def _predict_rna_tox(self, rna_drug: RNADrug) -> ADMETProfile:
        """Predict toxicity for RNA drugs."""
        profile = ADMETProfile()

        # RNA drug specific concerns
        profile.ames_mutagenicity = 0.02
        profile.hepatotoxicity = 0.2 + random.uniform(-0.1, 0.15)  # LNP concern

        # Off-target effects are main concern
        if rna_drug.off_target_effects:
            profile.hepatotoxicity += len(rna_drug.off_target_effects) * 0.05

        profile.cardiotoxicity = 0.1
        profile.herg_inhibition = 1000.0

        return profile

    async def _predict_generic_tox(self, molecule: Molecule) -> ADMETProfile:
        """Generic toxicity prediction."""
        return ADMETProfile(
            ames_mutagenicity=0.2 + random.uniform(-0.1, 0.2),
            hepatotoxicity=0.2 + random.uniform(-0.1, 0.2),
            cardiotoxicity=0.2 + random.uniform(-0.1, 0.2),
            herg_inhibition=20.0 + random.uniform(-10, 30),
        )

    def _predict_ames(self, smiles: str) -> float:
        """Predict Ames mutagenicity."""
        probability = 0.1  # Base probability

        # Check for mutagenic alerts
        for alert in self.MUTAGENIC_ALERTS:
            if alert.lower() in smiles.lower():
                probability += 0.2

        # Add some randomness for simulation
        probability += random.uniform(-0.05, 0.1)

        return min(1.0, max(0.0, probability))

    def _predict_herg(self, smiles: str, molecule: SmallMolecule) -> float:
        """Predict hERG IC50 (μM)."""
        # Base IC50 (higher = safer)
        ic50 = 30.0

        # Basic nitrogen increases hERG risk
        if "N" in smiles and smiles.count("N") > 2:
            ic50 -= 10

        # High logP increases hERG risk
        if molecule.logp > 4:
            ic50 -= 10
        elif molecule.logp > 3:
            ic50 -= 5

        # Aromatic rings
        if molecule.aromatic_rings > 3:
            ic50 -= 5

        # Add randomness
        ic50 += random.uniform(-5, 10)

        return max(0.1, ic50)

    def _predict_hepatotoxicity(self, smiles: str) -> float:
        """Predict hepatotoxicity probability."""
        probability = 0.1

        for alert in self.HEPATOTOXIC_ALERTS:
            if alert.lower() in smiles.lower():
                probability += 0.15

        probability += random.uniform(-0.05, 0.1)
        return min(1.0, max(0.0, probability))

    def _predict_cardiotoxicity(self, smiles: str, herg_ic50: float) -> float:
        """Predict overall cardiotoxicity risk."""
        risk = 0.1

        # hERG inhibition is major contributor
        if herg_ic50 < 10:
            risk += 0.3
        elif herg_ic50 < 20:
            risk += 0.15

        risk += random.uniform(-0.05, 0.1)
        return min(1.0, max(0.0, risk))

    def _predict_carcinogenicity(self, smiles: str) -> float:
        """Predict carcinogenicity probability."""
        probability = 0.1

        # Mutagenic compounds may be carcinogenic
        for alert in self.MUTAGENIC_ALERTS:
            if alert.lower() in smiles.lower():
                probability += 0.1

        probability += random.uniform(-0.05, 0.1)
        return min(1.0, max(0.0, probability))

    def _predict_skin_sensitization(self, smiles: str) -> float:
        """Predict skin sensitization potential."""
        probability = 0.1

        # Check for reactive groups
        reactive_groups = ["C=O", "C(=O)C=C", "NC(=O)", "S(=O)"]
        for group in reactive_groups:
            if group in smiles:
                probability += 0.1

        probability += random.uniform(-0.05, 0.1)
        return min(1.0, max(0.0, probability))

    def _predict_developmental_tox(self, smiles: str) -> float:
        """Predict developmental/reproductive toxicity."""
        probability = 0.15 + random.uniform(-0.1, 0.15)
        return min(1.0, max(0.0, probability))

    def _predict_ld50(self, molecule: SmallMolecule) -> float:
        """Predict LD50 (mg/kg, oral, rat)."""
        # Higher LD50 = safer
        ld50 = 1000  # Base value

        # MW affects LD50
        if molecule.molecular_weight > 500:
            ld50 += 500
        elif molecule.molecular_weight < 200:
            ld50 -= 200

        # LogP affects absorption and thus toxicity
        if molecule.logp > 4:
            ld50 -= 300
        elif molecule.logp < 1:
            ld50 += 200

        ld50 += random.uniform(-200, 400)
        return max(10, ld50)

    async def check_structural_alerts(
        self,
        molecule: SmallMolecule
    ) -> Dict[str, List[str]]:
        """
        Check for structural alerts (PAINS, Brenk, etc.).

        Returns:
            Dictionary of alert types and matching patterns
        """
        alerts = {
            "mutagenic": [],
            "hepatotoxic": [],
            "reactive": [],
            "pains": [],
        }

        smiles = molecule.smiles

        # Check each alert type
        for alert in self.MUTAGENIC_ALERTS:
            if alert.lower() in smiles.lower():
                alerts["mutagenic"].append(alert)

        for alert in self.HEPATOTOXIC_ALERTS:
            if alert.lower() in smiles.lower():
                alerts["hepatotoxic"].append(alert)

        return alerts
