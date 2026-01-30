"""
Target data models for biological targets in drug discovery.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any, Tuple
from enum import Enum
from datetime import datetime
import hashlib


class TargetType(Enum):
    """Types of biological targets."""
    PROTEIN = "protein"
    ENZYME = "enzyme"
    RECEPTOR = "receptor"
    ION_CHANNEL = "ion_channel"
    TRANSPORTER = "transporter"
    KINASE = "kinase"
    PROTEASE = "protease"
    GPCR = "gpcr"
    NUCLEAR_RECEPTOR = "nuclear_receptor"
    RNA = "rna"
    DNA = "dna"
    PROTEIN_PROTEIN = "protein_protein_interaction"


class DruggabilityLevel(Enum):
    """Druggability assessment levels."""
    HIGH = "high"
    MEDIUM = "medium"
    LOW = "low"
    UNDRUGGABLE = "undruggable"
    UNKNOWN = "unknown"


@dataclass
class BindingSite:
    """Represents a binding site on a target."""
    site_id: str
    name: str
    residues: List[str]  # e.g., ["ALA123", "GLY456"]
    center_coords: Tuple[float, float, float]  # x, y, z
    volume: float  # Å³
    druggability_score: float  # 0-1
    pocket_type: str  # orthosteric, allosteric, cryptic

    # Binding properties
    hydrophobicity: float = 0.0
    polarity: float = 0.0
    charge: float = 0.0
    aromatic_residues: int = 0

    # Predicted interactions
    hbond_donors: int = 0
    hbond_acceptors: int = 0

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {
            "site_id": self.site_id,
            "name": self.name,
            "residues": self.residues,
            "center_coords": self.center_coords,
            "volume": self.volume,
            "druggability_score": self.druggability_score,
            "pocket_type": self.pocket_type,
            "hydrophobicity": self.hydrophobicity,
            "polarity": self.polarity,
            "charge": self.charge,
            "aromatic_residues": self.aromatic_residues,
            "hbond_donors": self.hbond_donors,
            "hbond_acceptors": self.hbond_acceptors,
        }


@dataclass
class ProteinStructure:
    """Represents a 3D protein structure."""
    structure_id: str
    source: str  # PDB, AlphaFold, ESMFold, experimental
    pdb_content: Optional[str] = None
    pdb_file_path: Optional[str] = None

    # Quality metrics
    resolution: Optional[float] = None  # Å (for experimental)
    plddt_score: Optional[float] = None  # AlphaFold confidence
    ptm_score: Optional[float] = None  # AlphaFold template modeling

    # Structure info
    chain_ids: List[str] = field(default_factory=list)
    num_residues: int = 0
    sequence: Optional[str] = None

    # Metadata
    method: Optional[str] = None  # X-ray, cryo-EM, NMR, predicted
    deposition_date: Optional[datetime] = None

    def get_coordinates(self) -> Optional[Dict[str, List[Tuple[float, float, float]]]]:
        """Extract atomic coordinates from PDB content."""
        if not self.pdb_content:
            return None

        coords = {}
        for line in self.pdb_content.split('\n'):
            if line.startswith('ATOM') or line.startswith('HETATM'):
                chain = line[21]
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                if chain not in coords:
                    coords[chain] = []
                coords[chain].append((x, y, z))
        return coords

    def to_dict(self) -> Dict[str, Any]:
        """Convert to dictionary."""
        return {
            "structure_id": self.structure_id,
            "source": self.source,
            "resolution": self.resolution,
            "plddt_score": self.plddt_score,
            "ptm_score": self.ptm_score,
            "chain_ids": self.chain_ids,
            "num_residues": self.num_residues,
            "method": self.method,
        }


@dataclass
class Target:
    """
    Represents a biological target for drug discovery.

    This is the central data model for target-related information,
    including sequence, structure, binding sites, and druggability.
    """
    # Basic information
    target_id: str
    name: str
    gene_symbol: str
    target_type: TargetType
    organism: str = "Homo sapiens"

    # Sequence information
    sequence: str = ""
    uniprot_id: Optional[str] = None
    ensembl_id: Optional[str] = None
    ncbi_gene_id: Optional[str] = None

    # Structural information
    structures: List[ProteinStructure] = field(default_factory=list)
    binding_sites: List[BindingSite] = field(default_factory=list)
    primary_structure: Optional[ProteinStructure] = None

    # Druggability assessment
    druggability: DruggabilityLevel = DruggabilityLevel.UNKNOWN
    druggability_score: float = 0.0
    druggability_reasons: List[str] = field(default_factory=list)

    # Disease associations
    disease_associations: List[Dict[str, Any]] = field(default_factory=list)
    pathways: List[str] = field(default_factory=list)

    # Expression data
    tissue_expression: Dict[str, float] = field(default_factory=dict)
    disease_expression: Dict[str, float] = field(default_factory=dict)

    # Known modulators
    known_drugs: List[str] = field(default_factory=list)
    known_inhibitors: List[str] = field(default_factory=list)
    known_activators: List[str] = field(default_factory=list)

    # Safety considerations
    essential_gene: bool = False
    off_target_concerns: List[str] = field(default_factory=list)

    # Metadata
    created_at: datetime = field(default_factory=datetime.now)
    updated_at: datetime = field(default_factory=datetime.now)
    metadata: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        """Generate target_id if not provided."""
        if not self.target_id and self.uniprot_id:
            self.target_id = f"TGT_{self.uniprot_id}"
        elif not self.target_id:
            hash_input = f"{self.name}_{self.gene_symbol}_{self.sequence[:50] if self.sequence else ''}"
            self.target_id = f"TGT_{hashlib.md5(hash_input.encode()).hexdigest()[:12]}"

    @property
    def best_structure(self) -> Optional[ProteinStructure]:
        """Get the best available structure based on quality metrics."""
        if self.primary_structure:
            return self.primary_structure

        if not self.structures:
            return None

        # Prefer experimental structures with good resolution
        experimental = [s for s in self.structures if s.method != "predicted"]
        if experimental:
            return min(experimental, key=lambda s: s.resolution or float('inf'))

        # Fall back to predicted structures with best confidence
        predicted = [s for s in self.structures if s.plddt_score is not None]
        if predicted:
            return max(predicted, key=lambda s: s.plddt_score or 0)

        return self.structures[0]

    @property
    def primary_binding_site(self) -> Optional[BindingSite]:
        """Get the primary (most druggable) binding site."""
        if not self.binding_sites:
            return None

        orthosteric = [s for s in self.binding_sites if s.pocket_type == "orthosteric"]
        if orthosteric:
            return max(orthosteric, key=lambda s: s.druggability_score)

        return max(self.binding_sites, key=lambda s: s.druggability_score)

    @property
    def sequence_length(self) -> int:
        """Get sequence length."""
        return len(self.sequence)

    def add_structure(self, structure: ProteinStructure) -> None:
        """Add a structure to the target."""
        self.structures.append(structure)
        self.updated_at = datetime.now()

    def add_binding_site(self, site: BindingSite) -> None:
        """Add a binding site to the target."""
        self.binding_sites.append(site)
        self.updated_at = datetime.now()

    def set_druggability(self, level: DruggabilityLevel, score: float,
                         reasons: List[str]) -> None:
        """Set druggability assessment."""
        self.druggability = level
        self.druggability_score = score
        self.druggability_reasons = reasons
        self.updated_at = datetime.now()

    def to_dict(self) -> Dict[str, Any]:
        """Convert target to dictionary for serialization."""
        return {
            "target_id": self.target_id,
            "name": self.name,
            "gene_symbol": self.gene_symbol,
            "target_type": self.target_type.value,
            "organism": self.organism,
            "sequence": self.sequence,
            "uniprot_id": self.uniprot_id,
            "ensembl_id": self.ensembl_id,
            "structures": [s.to_dict() for s in self.structures],
            "binding_sites": [s.to_dict() for s in self.binding_sites],
            "druggability": self.druggability.value,
            "druggability_score": self.druggability_score,
            "druggability_reasons": self.druggability_reasons,
            "disease_associations": self.disease_associations,
            "pathways": self.pathways,
            "known_drugs": self.known_drugs,
            "essential_gene": self.essential_gene,
            "created_at": self.created_at.isoformat(),
            "updated_at": self.updated_at.isoformat(),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "Target":
        """Create Target from dictionary."""
        data = data.copy()
        data["target_type"] = TargetType(data["target_type"])
        data["druggability"] = DruggabilityLevel(data.get("druggability", "unknown"))

        # Convert nested objects
        if "structures" in data:
            data["structures"] = [ProteinStructure(**s) for s in data["structures"]]
        if "binding_sites" in data:
            data["binding_sites"] = [BindingSite(**s) for s in data["binding_sites"]]

        # Handle datetime
        if "created_at" in data and isinstance(data["created_at"], str):
            data["created_at"] = datetime.fromisoformat(data["created_at"])
        if "updated_at" in data and isinstance(data["updated_at"], str):
            data["updated_at"] = datetime.fromisoformat(data["updated_at"])

        return cls(**data)

    def __str__(self) -> str:
        return f"Target({self.name}, {self.gene_symbol}, {self.target_type.value})"

    def __repr__(self) -> str:
        return (f"Target(target_id='{self.target_id}', name='{self.name}', "
                f"gene_symbol='{self.gene_symbol}', type={self.target_type.value}, "
                f"druggability={self.druggability.value})")
