"""
Pharmacokinetics prediction module.

Predicts:
- Absorption (Caco-2, bioavailability)
- Distribution (Vd, PPB, BBB)
- Metabolism (CYP, metabolic stability)
- Excretion (clearance, half-life)
"""

import logging
from typing import Dict, Optional, Any
import random

from drugdev.models.molecule import (
    Molecule, SmallMolecule, Peptide, Antibody, RNADrug,
    ADMETProfile, PKProfile
)
from drugdev.config import ADMETConfig

logger = logging.getLogger(__name__)


class PKPredictor:
    """
    Predicts pharmacokinetic parameters.

    Models:
    - ADME parameter prediction
    - Allometric scaling
    - Population PK
    """

    # CYP isoforms to predict
    CYP_ISOFORMS = ["CYP1A2", "CYP2C9", "CYP2C19", "CYP2D6", "CYP3A4"]

    def __init__(self, config: Optional[ADMETConfig] = None):
        """Initialize PK predictor."""
        self.config = config or ADMETConfig()

    async def predict(self, molecule: Molecule) -> PKProfile:
        """
        Predict PK parameters for a molecule.

        Args:
            molecule: Molecule to evaluate

        Returns:
            PKProfile with PK predictions
        """
        if isinstance(molecule, SmallMolecule):
            return await self._predict_small_molecule_pk(molecule)
        elif isinstance(molecule, Peptide):
            return await self._predict_peptide_pk(molecule)
        elif isinstance(molecule, Antibody):
            return await self._predict_antibody_pk(molecule)
        elif isinstance(molecule, RNADrug):
            return await self._predict_rna_pk(molecule)
        else:
            return PKProfile()

    async def _predict_small_molecule_pk(
        self,
        molecule: SmallMolecule
    ) -> PKProfile:
        """Predict PK for small molecules."""
        profile = PKProfile()

        # Also update ADMET profile with ADME predictions
        admet = molecule.admet or ADMETProfile()

        # Absorption predictions
        admet.caco2_permeability = self._predict_caco2(molecule)
        admet.oral_bioavailability = self._predict_bioavailability(molecule)
        admet.pgp_substrate = self._predict_pgp_substrate(molecule)
        admet.hia = self._predict_hia(molecule)

        # Distribution predictions
        admet.vd = self._predict_vd(molecule)
        admet.plasma_protein_binding = self._predict_ppb(molecule)
        admet.bbb_penetration = self._predict_bbb(molecule)
        admet.fu_plasma = 1 - admet.plasma_protein_binding

        # Metabolism predictions
        admet.cyp_inhibition = self._predict_cyp_inhibition(molecule)
        admet.cyp_substrate = self._predict_cyp_substrate(molecule)
        admet.metabolic_stability = self._predict_metabolic_stability(molecule)

        # Excretion predictions
        admet.clearance = self._predict_clearance(molecule, admet.metabolic_stability)
        admet.half_life = self._predict_half_life(admet.vd, admet.clearance)

        # Update molecule ADMET profile
        molecule.admet = admet

        # PK profile for in vivo predictions
        profile.t_half = admet.half_life
        profile.cl = admet.clearance
        profile.vss = admet.vd

        return profile

    async def _predict_peptide_pk(self, peptide: Peptide) -> PKProfile:
        """Predict PK for peptides."""
        profile = PKProfile()
        admet = peptide.admet or ADMETProfile()

        # Peptides have different PK characteristics
        admet.oral_bioavailability = 0.01 + random.uniform(0, 0.05)  # Very low oral
        if peptide.cell_penetrating:
            admet.oral_bioavailability += 0.1

        admet.caco2_permeability = 10 + random.uniform(-5, 10)  # Low permeability
        admet.plasma_protein_binding = 0.3 + random.uniform(0, 0.4)

        # Peptides are cleared by proteases
        admet.clearance = 50 + random.uniform(-20, 100)  # mL/min/kg
        if peptide.plasma_stability and peptide.plasma_stability > 2:
            admet.clearance *= 0.5

        admet.half_life = 0.5 + random.uniform(0, 2)  # Short half-life
        if peptide.is_cyclic:
            admet.half_life *= 2

        peptide.admet = admet

        profile.t_half = admet.half_life
        profile.cl = admet.clearance
        profile.route = "subcutaneous"

        return profile

    async def _predict_antibody_pk(self, antibody: Antibody) -> PKProfile:
        """Predict PK for antibodies."""
        profile = PKProfile()
        admet = antibody.admet or ADMETProfile()

        # Antibodies have unique PK
        admet.oral_bioavailability = 0  # Not orally available
        admet.plasma_protein_binding = 0  # Not relevant

        # Antibody-specific parameters
        admet.vd = 0.05 + random.uniform(-0.02, 0.03)  # ~plasma volume
        admet.clearance = 0.2 + random.uniform(-0.1, 0.2)  # Very low CL

        # Long half-life for IgG
        if antibody.isotype in ["IgG1", "IgG2", "IgG4"]:
            admet.half_life = 21 * 24 + random.uniform(-5 * 24, 5 * 24)  # ~21 days
        else:
            admet.half_life = 7 * 24  # Shorter for other isotypes

        antibody.admet = admet

        profile.t_half = admet.half_life
        profile.cl = admet.clearance
        profile.vss = admet.vd
        profile.route = "intravenous"
        profile.dosing_frequency = "Q2W"  # Every 2 weeks

        return profile

    async def _predict_rna_pk(self, rna_drug: RNADrug) -> PKProfile:
        """Predict PK for RNA drugs."""
        profile = PKProfile()
        admet = rna_drug.admet or ADMETProfile()

        # RNA drug PK depends on delivery system
        admet.oral_bioavailability = 0

        if rna_drug.delivery_system == "LNP":
            admet.vd = 0.1 + random.uniform(-0.05, 0.1)
            admet.clearance = 0.5 + random.uniform(-0.2, 0.3)
            admet.half_life = 4 + random.uniform(-1, 4)  # Hours for distribution

        elif rna_drug.delivery_system == "GalNAc":
            admet.vd = 0.05
            admet.clearance = 0.1
            admet.half_life = 24 + random.uniform(-6, 12)  # Longer liver retention

        else:
            admet.clearance = 1.0
            admet.half_life = 1.0

        rna_drug.admet = admet

        profile.t_half = admet.half_life
        profile.cl = admet.clearance
        profile.route = "subcutaneous"

        return profile

    def _predict_caco2(self, molecule: SmallMolecule) -> float:
        """Predict Caco-2 permeability (nm/s)."""
        # Base on lipophilicity and size
        base = 50

        if molecule.logp > 0:
            base += molecule.logp * 30
        else:
            base -= abs(molecule.logp) * 20

        if molecule.molecular_weight > 500:
            base -= 30

        if molecule.tpsa > 140:
            base -= 40

        base += random.uniform(-20, 30)
        return max(1, base)

    def _predict_bioavailability(self, molecule: SmallMolecule) -> float:
        """Predict oral bioavailability (fraction)."""
        f = 0.5  # Base

        # Lipinski compliance helps
        f -= molecule.lipinski_violations * 0.1

        # LogP effect
        if 1 <= molecule.logp <= 3:
            f += 0.1
        elif molecule.logp > 5 or molecule.logp < 0:
            f -= 0.2

        # MW effect
        if molecule.molecular_weight > 500:
            f -= 0.1

        # TPSA effect
        if molecule.tpsa > 140:
            f -= 0.2

        f += random.uniform(-0.1, 0.1)
        return max(0.01, min(1.0, f))

    def _predict_pgp_substrate(self, molecule: SmallMolecule) -> bool:
        """Predict if molecule is P-glycoprotein substrate."""
        # Higher probability for larger, more polar molecules
        probability = 0.3
        if molecule.molecular_weight > 400:
            probability += 0.2
        if molecule.tpsa > 100:
            probability += 0.2

        return random.random() < probability

    def _predict_hia(self, molecule: SmallMolecule) -> float:
        """Predict human intestinal absorption (%)."""
        hia = 80

        # TPSA is key predictor
        if molecule.tpsa < 140:
            hia += 10
        else:
            hia -= (molecule.tpsa - 140) * 0.5

        hia += random.uniform(-10, 10)
        return max(10, min(100, hia))

    def _predict_vd(self, molecule: SmallMolecule) -> float:
        """Predict volume of distribution (L/kg)."""
        vd = 1.0  # Base

        # Lipophilic compounds distribute more
        if molecule.logp > 3:
            vd += molecule.logp * 0.5
        elif molecule.logp < 0:
            vd = 0.2

        # Basic compounds have higher Vd
        if "N" in molecule.smiles and "[N+]" not in molecule.smiles:
            vd *= 1.5

        vd += random.uniform(-0.3, 0.5)
        return max(0.1, min(20, vd))

    def _predict_ppb(self, molecule: SmallMolecule) -> float:
        """Predict plasma protein binding (fraction)."""
        ppb = 0.7  # Base

        # Lipophilic compounds bind more
        if molecule.logp > 3:
            ppb = 0.9 + molecule.logp * 0.02
        elif molecule.logp < 0:
            ppb = 0.3

        ppb += random.uniform(-0.1, 0.1)
        return max(0.1, min(0.99, ppb))

    def _predict_bbb(self, molecule: SmallMolecule) -> float:
        """Predict blood-brain barrier penetration (log ratio)."""
        bbb = 0

        # TPSA is critical
        if molecule.tpsa < 60:
            bbb = 0.5
        elif molecule.tpsa < 90:
            bbb = 0
        else:
            bbb = -0.5 - (molecule.tpsa - 90) * 0.01

        # MW effect
        if molecule.molecular_weight > 450:
            bbb -= 0.5

        # LogP effect
        if 1 <= molecule.logp <= 3:
            bbb += 0.3
        elif molecule.logp > 5:
            bbb -= 0.3

        bbb += random.uniform(-0.2, 0.2)
        return bbb

    def _predict_cyp_inhibition(
        self,
        molecule: SmallMolecule
    ) -> Dict[str, float]:
        """Predict CYP inhibition IC50 (μM)."""
        inhibition = {}

        for cyp in self.CYP_ISOFORMS:
            # Base IC50
            ic50 = 50 + random.uniform(-20, 30)

            # Adjust based on molecule properties
            if molecule.aromatic_rings > 2:
                ic50 -= 10

            if "N" in molecule.smiles:
                if cyp == "CYP2D6":  # CYP2D6 metabolizes amines
                    ic50 -= 15
                elif cyp == "CYP3A4":
                    ic50 -= 10

            inhibition[cyp] = max(0.1, ic50)

        return inhibition

    def _predict_cyp_substrate(
        self,
        molecule: SmallMolecule
    ) -> Dict[str, bool]:
        """Predict if molecule is CYP substrate."""
        substrate = {}

        for cyp in self.CYP_ISOFORMS:
            probability = 0.3
            if cyp == "CYP3A4":
                probability = 0.5  # Most common
            if "N" in molecule.smiles and cyp == "CYP2D6":
                probability = 0.6

            substrate[cyp] = random.random() < probability

        return substrate

    def _predict_metabolic_stability(self, molecule: SmallMolecule) -> float:
        """Predict metabolic stability (half-life in minutes, HLM)."""
        stability = 60  # Base

        # Lipophilic compounds less stable
        if molecule.logp > 3:
            stability -= (molecule.logp - 3) * 15

        # Larger molecules less stable
        if molecule.molecular_weight > 500:
            stability -= 20

        stability += random.uniform(-15, 20)
        return max(5, min(120, stability))

    def _predict_clearance(
        self,
        molecule: SmallMolecule,
        metabolic_stability: float
    ) -> float:
        """Predict hepatic clearance (mL/min/kg)."""
        # Based on metabolic stability
        if metabolic_stability > 60:
            cl = 10 + random.uniform(-5, 10)
        elif metabolic_stability > 30:
            cl = 30 + random.uniform(-10, 20)
        else:
            cl = 60 + random.uniform(-20, 40)

        return max(1, min(200, cl))

    def _predict_half_life(self, vd: float, clearance: float) -> float:
        """Predict half-life (hours) from Vd and CL."""
        if clearance <= 0:
            return 24.0

        # t1/2 = 0.693 * Vd / CL
        t_half = 0.693 * vd * 1000 / (clearance * 60)  # Convert to hours

        # Add some variability
        t_half += random.uniform(-t_half * 0.2, t_half * 0.2)

        return max(0.5, min(200, t_half))
