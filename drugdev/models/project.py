"""
Drug development project data model.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any
from enum import Enum
from datetime import datetime
import json
from pathlib import Path


class ProjectPhase(Enum):
    """Drug development project phases."""
    TARGET_IDENTIFICATION = "target_identification"
    TARGET_VALIDATION = "target_validation"
    HIT_DISCOVERY = "hit_discovery"
    HIT_TO_LEAD = "hit_to_lead"
    LEAD_OPTIMIZATION = "lead_optimization"
    PCC_SELECTION = "pcc_selection"
    PRECLINICAL = "preclinical"
    IND_PREPARATION = "ind_preparation"
    IND_SUBMITTED = "ind_submitted"
    CLINICAL = "clinical"


class PipelineStatus(Enum):
    """Pipeline execution status."""
    IDLE = "idle"
    RUNNING = "running"
    PAUSED = "paused"
    COMPLETED = "completed"
    FAILED = "failed"
    WAITING_INPUT = "waiting_input"


@dataclass
class TargetAnalysisResult:
    """Results from target analysis stage."""
    target_id: str
    structure_prediction_completed: bool = False
    binding_sites_identified: int = 0
    druggability_assessment: str = ""
    druggability_score: float = 0.0
    recommended_modalities: List[str] = field(default_factory=list)
    analysis_report: str = ""
    completed_at: Optional[datetime] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "target_id": self.target_id,
            "structure_prediction_completed": self.structure_prediction_completed,
            "binding_sites_identified": self.binding_sites_identified,
            "druggability_assessment": self.druggability_assessment,
            "druggability_score": self.druggability_score,
            "recommended_modalities": self.recommended_modalities,
            "completed_at": self.completed_at.isoformat() if self.completed_at else None,
        }


@dataclass
class MoleculeDiscoveryResult:
    """Results from molecule discovery stage."""
    modality: str  # small_molecule, peptide, antibody, rna
    molecules_generated: int = 0
    molecules_passing_filters: int = 0
    top_candidates: List[str] = field(default_factory=list)  # molecule_ids
    screening_report: str = ""
    completed_at: Optional[datetime] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "modality": self.modality,
            "molecules_generated": self.molecules_generated,
            "molecules_passing_filters": self.molecules_passing_filters,
            "top_candidates": self.top_candidates,
            "completed_at": self.completed_at.isoformat() if self.completed_at else None,
        }


@dataclass
class PCCResult:
    """Results from PCC selection."""
    pcc_molecule_id: str
    backup_molecules: List[str] = field(default_factory=list)
    overall_score: float = 0.0
    selection_criteria: Dict[str, float] = field(default_factory=dict)
    rationale: str = ""
    selected_at: Optional[datetime] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "pcc_molecule_id": self.pcc_molecule_id,
            "backup_molecules": self.backup_molecules,
            "overall_score": self.overall_score,
            "selection_criteria": self.selection_criteria,
            "rationale": self.rationale,
            "selected_at": self.selected_at.isoformat() if self.selected_at else None,
        }


@dataclass
class INDResult:
    """Results from IND preparation."""
    documents_generated: List[str] = field(default_factory=list)
    cmc_section_complete: bool = False
    pharmacology_section_complete: bool = False
    toxicology_section_complete: bool = False
    clinical_protocol_complete: bool = False
    output_path: str = ""
    completed_at: Optional[datetime] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "documents_generated": self.documents_generated,
            "cmc_section_complete": self.cmc_section_complete,
            "pharmacology_section_complete": self.pharmacology_section_complete,
            "toxicology_section_complete": self.toxicology_section_complete,
            "clinical_protocol_complete": self.clinical_protocol_complete,
            "output_path": self.output_path,
            "completed_at": self.completed_at.isoformat() if self.completed_at else None,
        }


@dataclass
class DrugProject:
    """
    Main project class that tracks the entire drug development pipeline.

    This class maintains the state of a drug development project from
    target identification through IND submission.
    """
    # Project identification
    project_id: str = ""
    name: str = ""
    description: str = ""
    therapeutic_area: str = ""
    indication: str = ""

    # Project status
    phase: ProjectPhase = ProjectPhase.TARGET_IDENTIFICATION
    status: PipelineStatus = PipelineStatus.IDLE
    progress_percentage: float = 0.0

    # Target information
    target_uniprot_id: Optional[str] = None
    target_gene_symbol: Optional[str] = None
    target_name: Optional[str] = None
    target_sequence: Optional[str] = None

    # Preferred modalities
    preferred_modalities: List[str] = field(default_factory=lambda: ["small_molecule"])

    # Results from each stage
    target_analysis: Optional[TargetAnalysisResult] = None
    molecule_discovery_results: List[MoleculeDiscoveryResult] = field(default_factory=list)
    pcc_result: Optional[PCCResult] = None
    ind_result: Optional[INDResult] = None

    # Stored molecules
    molecules: Dict[str, Any] = field(default_factory=dict)  # molecule_id -> Molecule dict

    # Constraints and criteria
    pk_constraints: Dict[str, Any] = field(default_factory=dict)
    safety_constraints: Dict[str, Any] = field(default_factory=dict)
    efficacy_criteria: Dict[str, Any] = field(default_factory=dict)

    # Timeline
    created_at: datetime = field(default_factory=datetime.now)
    updated_at: datetime = field(default_factory=datetime.now)
    target_ind_date: Optional[datetime] = None

    # Logs and history
    event_log: List[Dict[str, Any]] = field(default_factory=list)
    agent_conversations: List[Dict[str, Any]] = field(default_factory=list)

    # Output paths
    output_dir: str = ""

    def __post_init__(self):
        """Initialize project ID if not provided."""
        if not self.project_id:
            import hashlib
            hash_input = f"{self.name}_{self.created_at.isoformat()}"
            self.project_id = f"PROJ_{hashlib.md5(hash_input.encode()).hexdigest()[:12]}"

        if not self.output_dir:
            self.output_dir = f"./output/{self.project_id}"

    def log_event(self, event_type: str, message: str, data: Optional[Dict] = None) -> None:
        """Log an event in the project history."""
        event = {
            "timestamp": datetime.now().isoformat(),
            "type": event_type,
            "message": message,
            "data": data or {},
        }
        self.event_log.append(event)
        self.updated_at = datetime.now()

    def update_phase(self, new_phase: ProjectPhase) -> None:
        """Update project phase."""
        old_phase = self.phase
        self.phase = new_phase
        self.log_event(
            "phase_change",
            f"Phase changed from {old_phase.value} to {new_phase.value}"
        )
        self._update_progress()

    def update_status(self, new_status: PipelineStatus) -> None:
        """Update pipeline status."""
        self.status = new_status
        self.log_event("status_change", f"Status changed to {new_status.value}")

    def _update_progress(self) -> None:
        """Update progress percentage based on phase."""
        phase_progress = {
            ProjectPhase.TARGET_IDENTIFICATION: 5,
            ProjectPhase.TARGET_VALIDATION: 15,
            ProjectPhase.HIT_DISCOVERY: 30,
            ProjectPhase.HIT_TO_LEAD: 45,
            ProjectPhase.LEAD_OPTIMIZATION: 60,
            ProjectPhase.PCC_SELECTION: 75,
            ProjectPhase.PRECLINICAL: 85,
            ProjectPhase.IND_PREPARATION: 95,
            ProjectPhase.IND_SUBMITTED: 100,
        }
        self.progress_percentage = phase_progress.get(self.phase, 0)

    def add_molecule(self, molecule_dict: Dict[str, Any]) -> None:
        """Add a molecule to the project."""
        mol_id = molecule_dict.get("molecule_id")
        if mol_id:
            self.molecules[mol_id] = molecule_dict
            self.log_event("molecule_added", f"Added molecule {mol_id}")

    def set_target_analysis(self, result: TargetAnalysisResult) -> None:
        """Set target analysis results."""
        self.target_analysis = result
        self.log_event(
            "target_analysis_complete",
            f"Target analysis completed for {result.target_id}"
        )

    def add_molecule_discovery_result(self, result: MoleculeDiscoveryResult) -> None:
        """Add molecule discovery results."""
        self.molecule_discovery_results.append(result)
        self.log_event(
            "molecule_discovery_complete",
            f"Molecule discovery completed for {result.modality}: "
            f"{result.molecules_passing_filters} candidates"
        )

    def set_pcc(self, result: PCCResult) -> None:
        """Set PCC selection result."""
        self.pcc_result = result
        self.log_event(
            "pcc_selected",
            f"PCC selected: {result.pcc_molecule_id} (score: {result.overall_score:.2f})"
        )

    def set_ind_result(self, result: INDResult) -> None:
        """Set IND preparation result."""
        self.ind_result = result
        self.log_event("ind_complete", f"IND documents generated: {result.documents_generated}")

    def get_top_molecules(self, n: int = 10, modality: Optional[str] = None) -> List[Dict]:
        """Get top N molecules by overall score."""
        molecules = list(self.molecules.values())

        if modality:
            molecules = [m for m in molecules if m.get("molecule_type") == modality]

        molecules.sort(key=lambda m: m.get("overall_score", 0), reverse=True)
        return molecules[:n]

    def save(self, path: Optional[str] = None) -> str:
        """Save project to JSON file."""
        if path is None:
            Path(self.output_dir).mkdir(parents=True, exist_ok=True)
            path = f"{self.output_dir}/project.json"

        data = self.to_dict()
        with open(path, 'w') as f:
            json.dump(data, f, indent=2, default=str)

        return path

    @classmethod
    def load(cls, path: str) -> "DrugProject":
        """Load project from JSON file."""
        with open(path, 'r') as f:
            data = json.load(f)
        return cls.from_dict(data)

    def to_dict(self) -> Dict[str, Any]:
        """Convert project to dictionary."""
        return {
            "project_id": self.project_id,
            "name": self.name,
            "description": self.description,
            "therapeutic_area": self.therapeutic_area,
            "indication": self.indication,
            "phase": self.phase.value,
            "status": self.status.value,
            "progress_percentage": self.progress_percentage,
            "target_uniprot_id": self.target_uniprot_id,
            "target_gene_symbol": self.target_gene_symbol,
            "target_name": self.target_name,
            "target_sequence": self.target_sequence,
            "preferred_modalities": self.preferred_modalities,
            "target_analysis": self.target_analysis.to_dict() if self.target_analysis else None,
            "molecule_discovery_results": [r.to_dict() for r in self.molecule_discovery_results],
            "pcc_result": self.pcc_result.to_dict() if self.pcc_result else None,
            "ind_result": self.ind_result.to_dict() if self.ind_result else None,
            "molecules": self.molecules,
            "pk_constraints": self.pk_constraints,
            "safety_constraints": self.safety_constraints,
            "efficacy_criteria": self.efficacy_criteria,
            "created_at": self.created_at.isoformat(),
            "updated_at": self.updated_at.isoformat(),
            "target_ind_date": self.target_ind_date.isoformat() if self.target_ind_date else None,
            "event_log": self.event_log,
            "output_dir": self.output_dir,
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "DrugProject":
        """Create project from dictionary."""
        data = data.copy()

        # Convert enums
        data["phase"] = ProjectPhase(data.get("phase", "target_identification"))
        data["status"] = PipelineStatus(data.get("status", "idle"))

        # Convert datetimes
        for dt_field in ["created_at", "updated_at", "target_ind_date"]:
            if data.get(dt_field) and isinstance(data[dt_field], str):
                data[dt_field] = datetime.fromisoformat(data[dt_field])

        # Convert nested results
        if data.get("target_analysis"):
            data["target_analysis"] = TargetAnalysisResult(**data["target_analysis"])
        if data.get("molecule_discovery_results"):
            data["molecule_discovery_results"] = [
                MoleculeDiscoveryResult(**r) for r in data["molecule_discovery_results"]
            ]
        if data.get("pcc_result"):
            data["pcc_result"] = PCCResult(**data["pcc_result"])
        if data.get("ind_result"):
            data["ind_result"] = INDResult(**data["ind_result"])

        return cls(**data)

    def __str__(self) -> str:
        return f"DrugProject({self.name}, phase={self.phase.value}, progress={self.progress_percentage}%)"

    def get_summary(self) -> str:
        """Get a human-readable project summary."""
        summary = f"""
╔══════════════════════════════════════════════════════════════════╗
║  Drug Development Project: {self.name[:40]:<40} ║
╠══════════════════════════════════════════════════════════════════╣
║  Project ID: {self.project_id:<52} ║
║  Therapeutic Area: {self.therapeutic_area:<46} ║
║  Indication: {self.indication:<52} ║
╠══════════════════════════════════════════════════════════════════╣
║  Current Phase: {self.phase.value:<49} ║
║  Status: {self.status.value:<56} ║
║  Progress: {self.progress_percentage:>5.1f}% {'█' * int(self.progress_percentage / 5):<20} ║
╠══════════════════════════════════════════════════════════════════╣
║  Target: {self.target_name or 'Not specified':<55} ║
║  Gene Symbol: {self.target_gene_symbol or 'N/A':<51} ║
║  UniProt ID: {self.target_uniprot_id or 'N/A':<52} ║
╠══════════════════════════════════════════════════════════════════╣
║  Molecules in Pipeline: {len(self.molecules):<40} ║
║  Modalities: {', '.join(self.preferred_modalities):<52} ║
╚══════════════════════════════════════════════════════════════════╝
"""
        return summary
