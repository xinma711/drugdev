"""
Molecule data models for different drug modalities.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any, Tuple
from enum import Enum
from datetime import datetime
from abc import ABC
import hashlib


class MoleculeType(Enum):
    """Types of drug molecules."""
    SMALL_MOLECULE = "small_molecule"
    PEPTIDE = "peptide"
    ANTIBODY = "antibody"
    ADC = "antibody_drug_conjugate"
    RNA_SIRNA = "sirna"
    RNA_MRNA = "mrna"
    RNA_ASO = "antisense_oligonucleotide"
    RNA_APTAMER = "aptamer"
    PROTAC = "protac"
    MOLECULAR_GLUE = "molecular_glue"
    GENE_THERAPY = "gene_therapy"
    CELL_THERAPY = "cell_therapy"


class DevelopmentStage(Enum):
    """Drug development stages."""
    HIT = "hit"
    LEAD = "lead"
    LEAD_OPTIMIZED = "lead_optimized"
    PCC = "preclinical_candidate"
    IND_READY = "ind_ready"
    PHASE1 = "phase1"
    PHASE2 = "phase2"
    PHASE3 = "phase3"
    APPROVED = "approved"


@dataclass
class ADMETProfile:
    """ADMET (Absorption, Distribution, Metabolism, Excretion, Toxicity) profile."""
    # Absorption
    caco2_permeability: Optional[float] = None  # nm/s
    oral_bioavailability: Optional[float] = None  # fraction
    pgp_substrate: Optional[bool] = None
    hia: Optional[float] = None  # Human Intestinal Absorption %

    # Distribution
    vd: Optional[float] = None  # Volume of distribution L/kg
    plasma_protein_binding: Optional[float] = None  # fraction
    bbb_penetration: Optional[float] = None  # ratio
    fu_plasma: Optional[float] = None  # fraction unbound

    # Metabolism
    cyp_inhibition: Dict[str, float] = field(default_factory=dict)  # CYP isoform -> IC50
    cyp_substrate: Dict[str, bool] = field(default_factory=dict)
    metabolic_stability: Optional[float] = None  # half-life min
    clearance: Optional[float] = None  # mL/min/kg

    # Excretion
    half_life: Optional[float] = None  # hours
    renal_clearance: Optional[float] = None
    hepatic_clearance: Optional[float] = None

    # Toxicity
    ames_mutagenicity: Optional[float] = None  # probability
    herg_inhibition: Optional[float] = None  # IC50 μM
    hepatotoxicity: Optional[float] = None  # probability
    cardiotoxicity: Optional[float] = None  # probability
    ld50: Optional[float] = None  # mg/kg
    max_tolerated_dose: Optional[float] = None

    # Additional tox endpoints
    skin_sensitization: Optional[float] = None
    eye_irritation: Optional[float] = None
    carcinogenicity: Optional[float] = None
    developmental_tox: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {k: v for k, v in self.__dict__.items() if v is not None}

    @property
    def passes_safety_thresholds(self) -> Tuple[bool, List[str]]:
        """Check if profile passes common safety thresholds."""
        issues = []

        if self.ames_mutagenicity is not None and self.ames_mutagenicity > 0.5:
            issues.append(f"Ames mutagenicity risk: {self.ames_mutagenicity:.2f}")

        if self.herg_inhibition is not None and self.herg_inhibition < 10:
            issues.append(f"hERG inhibition concern: IC50 = {self.herg_inhibition:.1f} μM")

        if self.hepatotoxicity is not None and self.hepatotoxicity > 0.5:
            issues.append(f"Hepatotoxicity risk: {self.hepatotoxicity:.2f}")

        if self.cardiotoxicity is not None and self.cardiotoxicity > 0.5:
            issues.append(f"Cardiotoxicity risk: {self.cardiotoxicity:.2f}")

        return len(issues) == 0, issues


@dataclass
class PKProfile:
    """Pharmacokinetic profile."""
    # In vitro
    mic: Optional[float] = None  # Minimum inhibitory concentration
    ic50: Optional[float] = None  # nM
    ec50: Optional[float] = None  # nM
    ki: Optional[float] = None  # nM
    kd: Optional[float] = None  # nM

    # In vivo PK parameters
    cmax: Optional[float] = None  # ng/mL
    tmax: Optional[float] = None  # hours
    auc: Optional[float] = None  # ng·h/mL
    t_half: Optional[float] = None  # hours
    cl: Optional[float] = None  # mL/min/kg
    vss: Optional[float] = None  # L/kg
    mrt: Optional[float] = None  # Mean residence time

    # Dosing predictions
    predicted_human_dose: Optional[float] = None  # mg
    dosing_frequency: Optional[str] = None  # QD, BID, etc.

    species: str = "human"
    route: str = "oral"

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {k: v for k, v in self.__dict__.items() if v is not None}


@dataclass
class PDProfile:
    """Pharmacodynamic profile."""
    target_id: str = ""
    mechanism: str = ""  # inhibitor, agonist, antagonist, etc.

    # Binding characteristics
    kon: Optional[float] = None  # M⁻¹s⁻¹
    koff: Optional[float] = None  # s⁻¹
    residence_time: Optional[float] = None  # min

    # Selectivity
    selectivity_panel: Dict[str, float] = field(default_factory=dict)  # target -> fold selectivity
    off_targets: List[str] = field(default_factory=list)

    # Efficacy
    efficacy_score: Optional[float] = None  # 0-100
    functional_activity: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {k: v for k, v in self.__dict__.items() if v is not None}


@dataclass
class Molecule(ABC):
    """
    Base class for all drug molecules.
    """
    molecule_id: str = ""
    name: str = ""
    molecule_type: MoleculeType = MoleculeType.SMALL_MOLECULE
    stage: DevelopmentStage = DevelopmentStage.HIT

    # Profiles
    admet: ADMETProfile = field(default_factory=ADMETProfile)
    pk: PKProfile = field(default_factory=PKProfile)
    pd: PDProfile = field(default_factory=PDProfile)

    # Scoring
    overall_score: float = 0.0
    efficacy_score: float = 0.0
    safety_score: float = 0.0
    pk_score: float = 0.0
    synthesis_score: float = 0.0
    ip_score: float = 0.0

    # Target information
    target_id: Optional[str] = None
    binding_site_id: Optional[str] = None

    # Metadata
    source: str = ""  # generated, screened, literature
    created_at: datetime = field(default_factory=datetime.now)
    metadata: Dict[str, Any] = field(default_factory=dict)

    def calculate_overall_score(self, weights: Optional[Dict[str, float]] = None) -> float:
        """Calculate weighted overall score."""
        if weights is None:
            weights = {
                "efficacy": 0.30,
                "safety": 0.25,
                "pk": 0.20,
                "synthesis": 0.15,
                "ip": 0.10,
            }

        self.overall_score = (
            weights.get("efficacy", 0.3) * self.efficacy_score +
            weights.get("safety", 0.25) * self.safety_score +
            weights.get("pk", 0.2) * self.pk_score +
            weights.get("synthesis", 0.15) * self.synthesis_score +
            weights.get("ip", 0.1) * self.ip_score
        )
        return self.overall_score

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {
            "molecule_id": self.molecule_id,
            "name": self.name,
            "molecule_type": self.molecule_type.value,
            "stage": self.stage.value,
            "admet": self.admet.to_dict(),
            "pk": self.pk.to_dict(),
            "pd": self.pd.to_dict(),
            "overall_score": self.overall_score,
            "efficacy_score": self.efficacy_score,
            "safety_score": self.safety_score,
            "pk_score": self.pk_score,
            "synthesis_score": self.synthesis_score,
            "ip_score": self.ip_score,
            "target_id": self.target_id,
            "source": self.source,
            "created_at": self.created_at.isoformat(),
        }


@dataclass
class SmallMolecule(Molecule):
    """Small molecule drug."""
    smiles: str = ""
    inchi: str = ""
    inchi_key: str = ""
    molecular_formula: str = ""

    # Physicochemical properties
    molecular_weight: float = 0.0
    logp: float = 0.0
    tpsa: float = 0.0  # Topological polar surface area
    hbd: int = 0  # H-bond donors
    hba: int = 0  # H-bond acceptors
    rotatable_bonds: int = 0
    aromatic_rings: int = 0
    heavy_atoms: int = 0
    qed: float = 0.0  # Quantitative estimate of drug-likeness
    sa_score: float = 0.0  # Synthetic accessibility

    # Rule compliance
    lipinski_violations: int = 0
    veber_violations: int = 0
    brenk_alerts: List[str] = field(default_factory=list)
    pains_alerts: List[str] = field(default_factory=list)

    # Docking results
    docking_score: Optional[float] = None
    docking_poses: List[Dict[str, Any]] = field(default_factory=list)

    def __post_init__(self):
        self.molecule_type = MoleculeType.SMALL_MOLECULE
        if not self.molecule_id and self.smiles:
            self.molecule_id = f"SM_{hashlib.md5(self.smiles.encode()).hexdigest()[:12]}"

    @property
    def lipinski_compliant(self) -> bool:
        """Check Lipinski's Rule of Five compliance."""
        return self.lipinski_violations == 0

    @property
    def drug_like(self) -> bool:
        """Check overall drug-likeness."""
        return (self.lipinski_violations <= 1 and
                len(self.pains_alerts) == 0 and
                len(self.brenk_alerts) == 0 and
                self.qed > 0.3)

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        data = super().to_dict()
        data.update({
            "smiles": self.smiles,
            "inchi_key": self.inchi_key,
            "molecular_weight": self.molecular_weight,
            "logp": self.logp,
            "tpsa": self.tpsa,
            "hbd": self.hbd,
            "hba": self.hba,
            "rotatable_bonds": self.rotatable_bonds,
            "qed": self.qed,
            "sa_score": self.sa_score,
            "lipinski_violations": self.lipinski_violations,
            "docking_score": self.docking_score,
        })
        return data


@dataclass
class Peptide(Molecule):
    """Peptide drug."""
    sequence: str = ""
    modified_sequence: str = ""  # With modifications notation
    length: int = 0

    # Structural properties
    is_cyclic: bool = False
    disulfide_bonds: List[Tuple[int, int]] = field(default_factory=list)
    modifications: List[Dict[str, Any]] = field(default_factory=list)
    n_terminal: str = "free"  # free, acetyl, etc.
    c_terminal: str = "free"  # free, amide, etc.

    # Physicochemical
    molecular_weight: float = 0.0
    isoelectric_point: float = 0.0
    net_charge: float = 0.0
    hydrophobicity: float = 0.0
    instability_index: float = 0.0
    aliphatic_index: float = 0.0

    # Stability
    protease_stability: Dict[str, float] = field(default_factory=dict)
    plasma_stability: Optional[float] = None  # half-life in hours
    serum_stability: Optional[float] = None

    # Cell penetration
    cell_penetrating: bool = False
    cpp_score: Optional[float] = None

    def __post_init__(self):
        self.molecule_type = MoleculeType.PEPTIDE
        self.length = len(self.sequence) if self.sequence else 0
        if not self.molecule_id and self.sequence:
            self.molecule_id = f"PEP_{hashlib.md5(self.sequence.encode()).hexdigest()[:12]}"

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        data = super().to_dict()
        data.update({
            "sequence": self.sequence,
            "length": self.length,
            "is_cyclic": self.is_cyclic,
            "molecular_weight": self.molecular_weight,
            "isoelectric_point": self.isoelectric_point,
            "plasma_stability": self.plasma_stability,
            "cell_penetrating": self.cell_penetrating,
        })
        return data


@dataclass
class Antibody(Molecule):
    """Antibody drug (monoclonal antibody, nanobody, etc.)."""
    # Sequences
    heavy_chain: str = ""
    light_chain: str = ""
    vh_sequence: str = ""  # Variable heavy
    vl_sequence: str = ""  # Variable light

    # CDR regions
    cdr_h1: str = ""
    cdr_h2: str = ""
    cdr_h3: str = ""
    cdr_l1: str = ""
    cdr_l2: str = ""
    cdr_l3: str = ""

    # Antibody properties
    isotype: str = "IgG1"  # IgG1, IgG2, IgG4, etc.
    format: str = "full_igg"  # full_igg, fab, scfv, nanobody, bispecific
    species: str = "human"  # human, humanized, chimeric

    # Binding properties
    epitope: str = ""
    epitope_residues: List[str] = field(default_factory=list)
    paratope_residues: List[str] = field(default_factory=list)

    # Developability
    aggregation_propensity: Optional[float] = None
    viscosity: Optional[float] = None  # cP at concentration
    expression_yield: Optional[float] = None  # mg/L
    thermostability: Optional[float] = None  # Tm °C

    # Humanization
    humanness_score: Optional[float] = None
    immunogenicity_risk: Optional[float] = None

    # Effector functions
    adcc_activity: bool = True
    adcp_activity: bool = True
    cdc_activity: bool = True

    def __post_init__(self):
        self.molecule_type = MoleculeType.ANTIBODY
        if not self.molecule_id and self.vh_sequence:
            hash_input = f"{self.vh_sequence}_{self.vl_sequence}"
            self.molecule_id = f"AB_{hashlib.md5(hash_input.encode()).hexdigest()[:12]}"

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        data = super().to_dict()
        data.update({
            "isotype": self.isotype,
            "format": self.format,
            "species": self.species,
            "cdr_h3": self.cdr_h3,
            "aggregation_propensity": self.aggregation_propensity,
            "humanness_score": self.humanness_score,
            "immunogenicity_risk": self.immunogenicity_risk,
        })
        return data


@dataclass
class RNADrug(Molecule):
    """RNA-based drug (siRNA, ASO, mRNA, aptamer)."""
    sequence: str = ""
    target_sequence: str = ""  # Target mRNA sequence for siRNA/ASO
    length: int = 0

    # RNA type specific
    rna_type: str = "sirna"  # sirna, aso, mrna, aptamer
    sense_strand: str = ""  # For siRNA
    antisense_strand: str = ""

    # Modifications
    modifications: List[Dict[str, Any]] = field(default_factory=list)
    backbone_modification: str = "phosphorothioate"  # phosphorothioate, phosphodiester
    sugar_modification: str = ""  # 2'-O-methyl, 2'-F, LNA, etc.
    end_modifications: Dict[str, str] = field(default_factory=dict)

    # Delivery
    delivery_system: str = ""  # LNP, GalNAc, etc.
    targeting_ligand: str = ""

    # Properties
    gc_content: float = 0.0
    molecular_weight: float = 0.0
    tm: float = 0.0  # Melting temperature
    secondary_structure: str = ""

    # Activity
    knockdown_efficiency: Optional[float] = None  # % knockdown
    specificity_score: Optional[float] = None
    off_target_effects: List[Dict[str, Any]] = field(default_factory=list)

    # Stability
    nuclease_stability: Optional[float] = None
    serum_stability: Optional[float] = None

    def __post_init__(self):
        if self.rna_type == "sirna":
            self.molecule_type = MoleculeType.RNA_SIRNA
        elif self.rna_type == "aso":
            self.molecule_type = MoleculeType.RNA_ASO
        elif self.rna_type == "mrna":
            self.molecule_type = MoleculeType.RNA_MRNA
        elif self.rna_type == "aptamer":
            self.molecule_type = MoleculeType.RNA_APTAMER

        self.length = len(self.sequence) if self.sequence else 0
        if not self.molecule_id and self.sequence:
            self.molecule_id = f"RNA_{hashlib.md5(self.sequence.encode()).hexdigest()[:12]}"

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        data = super().to_dict()
        data.update({
            "sequence": self.sequence,
            "rna_type": self.rna_type,
            "length": self.length,
            "gc_content": self.gc_content,
            "delivery_system": self.delivery_system,
            "knockdown_efficiency": self.knockdown_efficiency,
        })
        return data
