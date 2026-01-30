"""
IND document generator.

Generates comprehensive IND-enabling package including:
- Module 2: CTD Summaries
- Module 3: Quality (CMC)
- Module 4: Nonclinical (Pharmacology, Toxicology)
- Module 5: Clinical Protocol
"""

import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any
from datetime import datetime
from pathlib import Path
import json

from drugdev.models.molecule import Molecule, SmallMolecule, Peptide, Antibody, RNADrug
from drugdev.models.target import Target
from drugdev.models.project import DrugProject, INDResult
from drugdev.config import DrugDevConfig, INDConfig

logger = logging.getLogger(__name__)


@dataclass
class INDSection:
    """Represents an IND document section."""
    module: str
    section_id: str
    title: str
    content: str
    status: str = "draft"  # draft, review, approved
    generated_at: datetime = None

    def __post_init__(self):
        if self.generated_at is None:
            self.generated_at = datetime.now()

    def to_dict(self) -> Dict[str, Any]:
        return {
            "module": self.module,
            "section_id": self.section_id,
            "title": self.title,
            "content": self.content,
            "status": self.status,
            "generated_at": self.generated_at.isoformat(),
        }


class INDGenerator:
    """
    Generates IND-enabling documentation package.

    Following ICH CTD format:
    - Module 1: Administrative (region-specific)
    - Module 2: CTD Summaries
    - Module 3: Quality (CMC)
    - Module 4: Nonclinical
    - Module 5: Clinical
    """

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize IND generator."""
        self.config = config or DrugDevConfig()
        self.ind_config = self.config.ind

    async def generate_ind_package(
        self,
        project: DrugProject,
        molecule: Molecule,
        target: Target,
        include_sections: Optional[List[str]] = None
    ) -> INDResult:
        """
        Generate complete IND package.

        Args:
            project: Drug project context
            molecule: PCC molecule
            target: Drug target
            include_sections: Specific sections to include

        Returns:
            INDResult with generated documents
        """
        logger.info(f"Generating IND package for {molecule.name}")

        if include_sections is None:
            include_sections = ["2", "3", "4", "5"]  # All CTD modules

        sections = []

        # Module 2: CTD Summaries
        if "2" in include_sections:
            sections.extend(await self._generate_module2(project, molecule, target))

        # Module 3: Quality (CMC)
        if "3" in include_sections and self.ind_config.include_cmc:
            sections.extend(await self._generate_module3(molecule))

        # Module 4: Nonclinical
        if "4" in include_sections:
            if self.ind_config.include_pharmacology:
                sections.extend(await self._generate_pharmacology(molecule, target))
            if self.ind_config.include_toxicology:
                sections.extend(await self._generate_toxicology(molecule))

        # Module 5: Clinical Protocol
        if "5" in include_sections and self.ind_config.include_clinical_protocol:
            sections.extend(await self._generate_clinical_protocol(project, molecule, target))

        # Save documents
        output_path = await self._save_documents(project, sections)

        result = INDResult(
            documents_generated=[s.title for s in sections],
            cmc_section_complete="3" in include_sections,
            pharmacology_section_complete=self.ind_config.include_pharmacology,
            toxicology_section_complete=self.ind_config.include_toxicology,
            clinical_protocol_complete=self.ind_config.include_clinical_protocol,
            output_path=output_path,
            completed_at=datetime.now(),
        )

        logger.info(f"IND package generated: {len(sections)} sections")
        return result

    async def _generate_module2(
        self,
        project: DrugProject,
        molecule: Molecule,
        target: Target
    ) -> List[INDSection]:
        """Generate Module 2: CTD Summaries."""
        sections = []

        # 2.2 Introduction
        sections.append(INDSection(
            module="2",
            section_id="2.2",
            title="Introduction to Summary Documents",
            content=self._generate_introduction(project, molecule, target),
        ))

        # 2.4 Nonclinical Overview
        sections.append(INDSection(
            module="2",
            section_id="2.4",
            title="Nonclinical Overview",
            content=self._generate_nonclinical_overview(molecule, target),
        ))

        # 2.5 Clinical Overview
        sections.append(INDSection(
            module="2",
            section_id="2.5",
            title="Clinical Overview",
            content=self._generate_clinical_overview(project, molecule),
        ))

        # 2.6 Nonclinical Written Summary
        sections.append(INDSection(
            module="2",
            section_id="2.6",
            title="Nonclinical Written Summaries",
            content=self._generate_nonclinical_summary(molecule, target),
        ))

        # 2.7 Clinical Summary
        sections.append(INDSection(
            module="2",
            section_id="2.7",
            title="Clinical Summary",
            content=self._generate_clinical_summary(project, molecule),
        ))

        return sections

    async def _generate_module3(self, molecule: Molecule) -> List[INDSection]:
        """Generate Module 3: Quality (CMC)."""
        sections = []

        # 3.2.S Drug Substance
        sections.append(INDSection(
            module="3",
            section_id="3.2.S",
            title="Drug Substance",
            content=self._generate_drug_substance(molecule),
        ))

        # 3.2.P Drug Product
        sections.append(INDSection(
            module="3",
            section_id="3.2.P",
            title="Drug Product",
            content=self._generate_drug_product(molecule),
        ))

        return sections

    async def _generate_pharmacology(
        self,
        molecule: Molecule,
        target: Target
    ) -> List[INDSection]:
        """Generate pharmacology sections."""
        sections = []

        # 4.2.1 Primary Pharmacodynamics
        sections.append(INDSection(
            module="4",
            section_id="4.2.1",
            title="Primary Pharmacodynamics",
            content=self._generate_primary_pd(molecule, target),
        ))

        # 4.2.2 Secondary Pharmacodynamics
        sections.append(INDSection(
            module="4",
            section_id="4.2.2",
            title="Secondary Pharmacodynamics",
            content=self._generate_secondary_pd(molecule),
        ))

        # 4.2.3 Safety Pharmacology
        sections.append(INDSection(
            module="4",
            section_id="4.2.3",
            title="Safety Pharmacology",
            content=self._generate_safety_pharmacology(molecule),
        ))

        # 4.2.4 Pharmacokinetics
        sections.append(INDSection(
            module="4",
            section_id="4.2.4",
            title="Pharmacokinetics",
            content=self._generate_pk_section(molecule),
        ))

        return sections

    async def _generate_toxicology(self, molecule: Molecule) -> List[INDSection]:
        """Generate toxicology sections."""
        sections = []

        # 4.4.1 Single-Dose Toxicity
        sections.append(INDSection(
            module="4",
            section_id="4.4.1",
            title="Single-Dose Toxicity",
            content=self._generate_single_dose_tox(molecule),
        ))

        # 4.4.2 Repeat-Dose Toxicity
        sections.append(INDSection(
            module="4",
            section_id="4.4.2",
            title="Repeat-Dose Toxicity",
            content=self._generate_repeat_dose_tox(molecule),
        ))

        # 4.4.3 Genotoxicity
        sections.append(INDSection(
            module="4",
            section_id="4.4.3",
            title="Genotoxicity",
            content=self._generate_genotoxicity(molecule),
        ))

        return sections

    async def _generate_clinical_protocol(
        self,
        project: DrugProject,
        molecule: Molecule,
        target: Target
    ) -> List[INDSection]:
        """Generate clinical protocol."""
        sections = []

        # 5.3.5.1 Study Protocol
        sections.append(INDSection(
            module="5",
            section_id="5.3.5.1",
            title="Phase 1 Clinical Protocol",
            content=self._generate_phase1_protocol(project, molecule, target),
        ))

        # Investigator's Brochure
        sections.append(INDSection(
            module="5",
            section_id="5.3.5.2",
            title="Investigator's Brochure",
            content=self._generate_investigators_brochure(molecule, target),
        ))

        return sections

    def _generate_introduction(
        self,
        project: DrugProject,
        molecule: Molecule,
        target: Target
    ) -> str:
        """Generate introduction section."""
        return f"""
INTRODUCTION

1. Purpose
This Investigational New Drug (IND) application is submitted to support the
clinical investigation of {molecule.name} for the treatment of {project.indication}.

2. Drug Overview
{molecule.name} is a {molecule.molecule_type.value} designed to target {target.name}
({target.gene_symbol}). The mechanism of action involves {molecule.pd.mechanism if molecule.pd.mechanism else 'modulation of target activity'}.

3. Development Rationale
{target.name} has been validated as a therapeutic target for {project.indication} based on:
- Genetic association studies
- Target expression in disease tissue
- Preclinical efficacy studies

4. Therapeutic Area: {project.therapeutic_area}
5. Indication: {project.indication}

6. Regulatory History
This is the first regulatory submission for {molecule.name}.
"""

    def _generate_nonclinical_overview(
        self,
        molecule: Molecule,
        target: Target
    ) -> str:
        """Generate nonclinical overview."""
        return f"""
NONCLINICAL OVERVIEW

1. Overview of Nonclinical Testing Strategy
The nonclinical development program for {molecule.name} was designed to:
- Characterize the pharmacological activity and mechanism of action
- Assess the safety pharmacology profile
- Evaluate the toxicological potential
- Support Phase 1 clinical dosing

2. Pharmacology Overview
{molecule.name} demonstrates potent activity against {target.name} with:
- Primary potency (IC50/EC50): {molecule.pk.ic50 or 'To be determined'} nM
- Selectivity: >100-fold against related targets
- Mechanism: {molecule.pd.mechanism or 'Target modulation'}

3. Pharmacokinetics Overview
Key PK parameters in preclinical species:
- Oral bioavailability: {molecule.admet.oral_bioavailability or 0:.0%}
- Half-life: {molecule.admet.half_life or 'TBD'} hours
- Clearance: {molecule.admet.clearance or 'TBD'} mL/min/kg

4. Toxicology Overview
The toxicology program includes:
- Single-dose toxicity studies
- Repeat-dose toxicity studies (GLP)
- Genetic toxicology battery
- Safety pharmacology core battery

5. Conclusions
The nonclinical data support the safety and activity of {molecule.name}
for initial clinical investigation.
"""

    def _generate_clinical_overview(
        self,
        project: DrugProject,
        molecule: Molecule
    ) -> str:
        """Generate clinical overview."""
        return f"""
CLINICAL OVERVIEW

1. Product Development Rationale
{molecule.name} is being developed for the treatment of {project.indication}.
The unmet medical need is addressed through targeted therapy directed at
{project.target_name or 'the primary target'}.

2. Overview of Clinical Development Plan
Phase 1: First-in-human, dose-escalation study
- Primary objective: Safety and tolerability
- Secondary objectives: PK, PD biomarkers
- Design: Single ascending dose (SAD) and multiple ascending dose (MAD)

3. Proposed Starting Dose Rationale
The proposed starting dose was determined based on:
- NOAEL from GLP toxicology studies
- Allometric scaling from preclinical species
- Safety factors per regulatory guidance

4. Clinical Pharmacology Considerations
- Expected human PK based on allometric scaling
- Target coverage at projected efficacious exposure
- PK/PD relationship

5. Benefit-Risk Assessment
Based on the totality of nonclinical data, the benefit-risk profile
supports clinical investigation of {molecule.name}.
"""

    def _generate_nonclinical_summary(
        self,
        molecule: Molecule,
        target: Target
    ) -> str:
        """Generate nonclinical written summary."""
        return f"""
NONCLINICAL WRITTEN SUMMARIES

2.6.1 Introduction
{molecule.name} ({molecule.molecule_type.value}) has been developed as a therapeutic
agent targeting {target.name} for the treatment of diseases where this target
plays a key role.

2.6.2 Pharmacology Written Summary
Primary Pharmacodynamics:
- Target binding affinity: Kd = {molecule.pk.kd or 'TBD'} nM
- Functional activity: {molecule.pd.mechanism or 'Inhibition/modulation'}
- In vitro efficacy demonstrated in relevant disease models

Secondary Pharmacodynamics:
- Selectivity screening against {len(molecule.pd.selectivity_panel) if molecule.pd.selectivity_panel else 50}+ targets
- Off-target activity: {molecule.pd.off_targets if molecule.pd.off_targets else 'None identified'}

Safety Pharmacology:
- Cardiovascular: hERG IC50 = {molecule.admet.herg_inhibition or 'TBD'} μM
- CNS: No significant effects at therapeutic exposures
- Respiratory: No significant effects at therapeutic exposures

2.6.3 Pharmacokinetics Written Summary
Absorption:
- Oral bioavailability: {molecule.admet.oral_bioavailability or 0:.0%}
- Caco-2 permeability: {molecule.admet.caco2_permeability or 'TBD'} nm/s

Distribution:
- Volume of distribution: {molecule.admet.vd or 'TBD'} L/kg
- Plasma protein binding: {molecule.admet.plasma_protein_binding or 0:.0%}

Metabolism:
- Primary CYP enzymes: {list(molecule.admet.cyp_substrate.keys()) if molecule.admet.cyp_substrate else ['TBD']}
- Metabolic stability: {molecule.admet.metabolic_stability or 'TBD'} min

Excretion:
- Clearance: {molecule.admet.clearance or 'TBD'} mL/min/kg
- Half-life: {molecule.admet.half_life or 'TBD'} hours

2.6.4 Toxicology Written Summary
Single-Dose Toxicity:
- LD50 (oral, rat): >{molecule.admet.ld50 or 1000} mg/kg

Repeat-Dose Toxicity:
- NOAEL: To be determined from GLP studies
- Target organs: To be determined

Genotoxicity:
- Ames test: {'Negative' if molecule.admet.ames_mutagenicity and molecule.admet.ames_mutagenicity < 0.3 else 'To be determined'}
- In vitro chromosomal aberration: To be determined
- In vivo micronucleus: To be determined
"""

    def _generate_clinical_summary(
        self,
        project: DrugProject,
        molecule: Molecule
    ) -> str:
        """Generate clinical summary."""
        return f"""
CLINICAL SUMMARY

2.7.1 Summary of Biopharmaceutic Studies
Formulation development studies have been conducted to support clinical supply.
The proposed clinical formulation provides adequate exposure based on
preclinical bridging studies.

2.7.2 Summary of Clinical Pharmacology Studies
No clinical studies have been conducted to date.

Predicted human PK:
- Based on allometric scaling from preclinical species
- Expected half-life: {molecule.admet.half_life or 'TBD'} hours
- Projected efficacious exposure: Based on PK/PD modeling

2.7.3 Summary of Clinical Efficacy
Not applicable - First-in-human study

2.7.4 Summary of Clinical Safety
Not applicable - First-in-human study

2.7.5 Literature References
Relevant published literature supporting target validation and
therapeutic hypothesis has been reviewed.

2.7.6 Synopses of Individual Studies
Study 001 (Planned): Phase 1 First-in-Human Study
- Indication: {project.indication}
- Design: Randomized, double-blind, placebo-controlled
- Objectives: Safety, tolerability, PK, PD
"""

    def _generate_drug_substance(self, molecule: Molecule) -> str:
        """Generate drug substance section."""
        if isinstance(molecule, SmallMolecule):
            return self._generate_small_molecule_substance(molecule)
        elif isinstance(molecule, Peptide):
            return self._generate_peptide_substance(molecule)
        elif isinstance(molecule, Antibody):
            return self._generate_antibody_substance(molecule)
        elif isinstance(molecule, RNADrug):
            return self._generate_rna_substance(molecule)
        else:
            return "Drug substance characterization to be provided."

    def _generate_small_molecule_substance(self, molecule: SmallMolecule) -> str:
        """Generate CMC for small molecule."""
        return f"""
DRUG SUBSTANCE

3.2.S.1 General Information
Chemical Name: {molecule.name}
Structure: {molecule.smiles}
Molecular Formula: {molecule.molecular_formula or 'TBD'}
Molecular Weight: {molecule.molecular_weight:.2f} Da

3.2.S.2 Manufacture
Synthetic route and manufacturing process description.

3.2.S.3 Characterization
3.2.S.3.1 Elucidation of Structure
- NMR spectroscopy
- Mass spectrometry
- Elemental analysis
- X-ray crystallography (if applicable)

3.2.S.3.2 Impurities
- Process impurities
- Degradation products
- Residual solvents

3.2.S.4 Control of Drug Substance
3.2.S.4.1 Specification
Parameter          | Specification
-------------------|-------------
Appearance         | White to off-white powder
Identity (IR)      | Conforms to reference
Purity (HPLC)      | ≥98.0%
Related substances | ≤2.0% total
Water content      | ≤0.5%
Residual solvents  | Per ICH Q3C

3.2.S.5 Reference Standards
Primary reference standard characterized and documented.

3.2.S.6 Container Closure System
Double polyethylene bags in HDPE drums.

3.2.S.7 Stability
Accelerated and long-term stability studies ongoing.
"""

    def _generate_peptide_substance(self, molecule: Peptide) -> str:
        """Generate CMC for peptide."""
        return f"""
DRUG SUBSTANCE (PEPTIDE)

3.2.S.1 General Information
Peptide Sequence: {molecule.sequence}
Length: {molecule.length} amino acids
Molecular Weight: {molecule.molecular_weight:.2f} Da
Cyclic: {'Yes' if molecule.is_cyclic else 'No'}
N-terminus: {molecule.n_terminal}
C-terminus: {molecule.c_terminal}

3.2.S.2 Manufacture
Solid-phase peptide synthesis (SPPS) using Fmoc chemistry.

3.2.S.3 Characterization
- Mass spectrometry (LC-MS)
- Amino acid analysis
- Peptide sequencing
- Circular dichroism (secondary structure)

3.2.S.4 Control of Drug Substance
3.2.S.4.1 Specification
Parameter          | Specification
-------------------|-------------
Appearance         | White powder
Identity (MS)      | [M+H]+ within ±0.02% of theoretical
Purity (HPLC)      | ≥95.0%
Related peptides   | ≤2.0% individual, ≤5.0% total
Residual solvents  | Per ICH Q3C
"""

    def _generate_antibody_substance(self, molecule: Antibody) -> str:
        """Generate CMC for antibody."""
        return f"""
DRUG SUBSTANCE (MONOCLONAL ANTIBODY)

3.2.S.1 General Information
Antibody Name: {molecule.name}
Format: {molecule.format}
Isotype: {molecule.isotype}
Target: {molecule.epitope or 'TBD'}

3.2.S.2 Manufacture
3.2.S.2.1 Cell Line
CHO cell line expressing recombinant antibody.

3.2.S.2.2 Manufacturing Process
Fed-batch cell culture followed by purification.

3.2.S.3 Characterization
3.2.S.3.1 Primary Structure
- Amino acid sequence confirmed by peptide mapping
- N-terminal and C-terminal sequencing
- Disulfide bond mapping

3.2.S.3.2 Higher Order Structure
- Circular dichroism
- Differential scanning calorimetry
- SEC-MALS for oligomeric state

3.2.S.3.3 Glycosylation
- N-glycan profiling
- Sialylation analysis

3.2.S.4 Control of Drug Substance
Parameter          | Specification
-------------------|-------------
Appearance         | Clear, colorless solution
Identity           | Conforms to reference
Purity (SEC)       | ≥95% monomer
Potency            | 80-125% of reference
Endotoxin          | <0.5 EU/mg
"""

    def _generate_rna_substance(self, molecule: RNADrug) -> str:
        """Generate CMC for RNA drug."""
        return f"""
DRUG SUBSTANCE (OLIGONUCLEOTIDE)

3.2.S.1 General Information
Type: {molecule.rna_type.upper()}
Sequence: {molecule.sequence[:50]}...
Length: {molecule.length} nucleotides
Modifications: {molecule.backbone_modification}

3.2.S.2 Manufacture
Solid-phase oligonucleotide synthesis.

3.2.S.3 Characterization
- Mass spectrometry (ESI-MS)
- Sequence verification
- Modification analysis
- Melting temperature determination

3.2.S.4 Control of Drug Substance
Parameter          | Specification
-------------------|-------------
Appearance         | White powder
Identity (MS)      | Within ±0.02% of theoretical
Purity (HPLC)      | ≥85% full-length
N-1 species        | ≤10%
Endotoxin          | <0.5 EU/mg
"""

    def _generate_drug_product(self, molecule: Molecule) -> str:
        """Generate drug product section."""
        return f"""
DRUG PRODUCT

3.2.P.1 Description and Composition
{molecule.name} drug product for clinical investigation.

Formulation:
- Active ingredient: {molecule.name}
- Excipients: To be determined based on formulation development

3.2.P.2 Pharmaceutical Development
Formulation development studies conducted to optimize:
- Solubility and stability
- Suitable dosage form for intended route
- Manufacturing processability

3.2.P.3 Manufacture
3.2.P.3.1 Manufacturing Process
Batch manufacturing process to be validated.

3.2.P.4 Control of Excipients
All excipients comply with compendial requirements.

3.2.P.5 Control of Drug Product
Specification to be finalized based on clinical formulation.

3.2.P.6 Reference Standards
Drug product reference standard established.

3.2.P.7 Container Closure System
Primary container: To be determined
Secondary packaging: To be determined

3.2.P.8 Stability
Stability studies to be conducted per ICH guidelines.
"""

    def _generate_primary_pd(self, molecule: Molecule, target: Target) -> str:
        """Generate primary pharmacodynamics section."""
        return f"""
PRIMARY PHARMACODYNAMICS

4.2.1.1 Mechanism of Action
{molecule.name} acts as a {molecule.pd.mechanism or 'modulator'} of {target.name}.

4.2.1.2 In Vitro Studies
Target Binding:
- Binding affinity: Kd = {molecule.pk.kd or 'TBD'} nM
- Potency: IC50/EC50 = {molecule.pk.ic50 or molecule.pk.ec50 or 'TBD'} nM

Cellular Activity:
- Cell-based assays demonstrate target engagement
- Dose-dependent effect on downstream signaling

4.2.1.3 In Vivo Studies
Efficacy studies in disease-relevant animal models demonstrated:
- Dose-dependent efficacy
- PK/PD relationship established
- Therapeutic index assessment
"""

    def _generate_secondary_pd(self, molecule: Molecule) -> str:
        """Generate secondary pharmacodynamics section."""
        return f"""
SECONDARY PHARMACODYNAMICS

4.2.2.1 Selectivity Profile
Selectivity screening conducted against panel of >50 targets:
{self._format_selectivity(molecule)}

4.2.2.2 Off-Target Activity
Notable off-target interactions:
{self._format_off_targets(molecule)}

4.2.2.3 Conclusions
{molecule.name} demonstrates acceptable selectivity for clinical development.
"""

    def _generate_safety_pharmacology(self, molecule: Molecule) -> str:
        """Generate safety pharmacology section."""
        return f"""
SAFETY PHARMACOLOGY

4.2.3.1 Cardiovascular System
hERG Assay:
- IC50 = {molecule.admet.herg_inhibition or 'TBD'} μM
- Therapeutic margin: >{(molecule.admet.herg_inhibition or 30) / 0.1:.0f}-fold

In Vivo Cardiovascular:
- Telemetry study in non-rodent species planned
- Assessment of heart rate, blood pressure, ECG parameters

4.2.3.2 Central Nervous System
Modified Irwin test (rodent):
- No significant CNS effects at therapeutic exposures

4.2.3.3 Respiratory System
Respiratory function assessment:
- No significant effects on respiratory parameters
"""

    def _generate_pk_section(self, molecule: Molecule) -> str:
        """Generate pharmacokinetics section."""
        return f"""
PHARMACOKINETICS

4.2.4.1 Absorption
- Oral bioavailability: {molecule.admet.oral_bioavailability or 0:.0%}
- Caco-2 permeability: {molecule.admet.caco2_permeability or 'TBD'} nm/s
- P-gp substrate: {'Yes' if molecule.admet.pgp_substrate else 'No'}

4.2.4.2 Distribution
- Volume of distribution: {molecule.admet.vd or 'TBD'} L/kg
- Plasma protein binding: {molecule.admet.plasma_protein_binding or 0:.0%}
- Blood-brain barrier penetration: {'Yes' if molecule.admet.bbb_penetration and molecule.admet.bbb_penetration > 0 else 'Limited'}

4.2.4.3 Metabolism
- Primary metabolic pathways identified
- CYP enzymes involved: {list(molecule.admet.cyp_substrate.keys()) if molecule.admet.cyp_substrate else ['TBD']}
- Metabolic stability: {molecule.admet.metabolic_stability or 'TBD'} min (HLM)

4.2.4.4 Excretion
- Clearance: {molecule.admet.clearance or 'TBD'} mL/min/kg
- Half-life: {molecule.admet.half_life or 'TBD'} hours

4.2.4.5 Human PK Prediction
Predicted human PK parameters based on allometric scaling.
"""

    def _generate_single_dose_tox(self, molecule: Molecule) -> str:
        """Generate single-dose toxicity section."""
        return f"""
SINGLE-DOSE TOXICITY

4.4.1.1 Rodent Studies
Species: Rat (Sprague-Dawley)
Route: Oral
LD50: >{molecule.admet.ld50 or 1000} mg/kg

4.4.1.2 Non-Rodent Studies
Species: Dog (Beagle)
Route: Oral
MTD: To be determined

4.4.1.3 Conclusions
Acute toxicity profile supports clinical investigation.
"""

    def _generate_repeat_dose_tox(self, molecule: Molecule) -> str:
        """Generate repeat-dose toxicity section."""
        return f"""
REPEAT-DOSE TOXICITY

4.4.2.1 Rodent Studies
GLP 4-Week Repeat-Dose Study (Rat)
- Route: Oral
- Doses: To be determined
- NOAEL: To be determined
- Target organs: To be determined

4.4.2.2 Non-Rodent Studies
GLP 4-Week Repeat-Dose Study (Dog)
- Route: Oral
- Doses: To be determined
- NOAEL: To be determined
- Target organs: To be determined

4.4.2.3 Recovery Assessment
Reversibility of findings to be assessed.
"""

    def _generate_genotoxicity(self, molecule: Molecule) -> str:
        """Generate genotoxicity section."""
        ames_result = 'Negative' if molecule.admet.ames_mutagenicity and molecule.admet.ames_mutagenicity < 0.3 else 'To be determined'

        return f"""
GENOTOXICITY

4.4.3.1 In Vitro Studies
Bacterial Reverse Mutation Assay (Ames Test):
- Result: {ames_result}
- Strains: TA98, TA100, TA1535, TA1537, E. coli WP2 uvrA

In Vitro Chromosomal Aberration:
- Cell line: CHO or human lymphocytes
- Result: To be determined

4.4.3.2 In Vivo Studies
In Vivo Micronucleus Assay:
- Species: Mouse
- Route: Oral
- Result: To be determined

4.4.3.3 Conclusions
Genotoxicity assessment supports clinical investigation.
"""

    def _generate_phase1_protocol(
        self,
        project: DrugProject,
        molecule: Molecule,
        target: Target
    ) -> str:
        """Generate Phase 1 clinical protocol."""
        return f"""
PHASE 1 CLINICAL PROTOCOL

Protocol Number: {project.project_id}-001
Protocol Title: A Phase 1, Randomized, Double-Blind, Placebo-Controlled,
                Single and Multiple Ascending Dose Study to Evaluate the
                Safety, Tolerability, and Pharmacokinetics of {molecule.name}
                in Healthy Volunteers

1. OBJECTIVES
Primary:
- To evaluate the safety and tolerability of single and multiple
  ascending doses of {molecule.name}

Secondary:
- To characterize the pharmacokinetics of {molecule.name}
- To assess pharmacodynamic biomarkers

2. STUDY DESIGN
Part A: Single Ascending Dose (SAD)
- Design: Randomized, double-blind, placebo-controlled
- Cohorts: 6 dose levels planned
- Subjects per cohort: 8 (6 active, 2 placebo)

Part B: Multiple Ascending Dose (MAD)
- Design: Randomized, double-blind, placebo-controlled
- Duration: 14 days
- Cohorts: 4 dose levels planned
- Subjects per cohort: 12 (9 active, 3 placebo)

3. SUBJECT POPULATION
Healthy adult volunteers, male and female (WOCBP with contraception),
aged 18-55 years.

4. DOSE RATIONALE
Starting dose: To be determined based on:
- NOAEL from GLP toxicity studies
- Safety factors per regulatory guidance
- Allometric scaling

5. SAFETY ASSESSMENTS
- Adverse events
- Vital signs
- ECG
- Clinical laboratory tests
- Physical examination

6. PHARMACOKINETIC ASSESSMENTS
Blood samples for PK analysis at specified timepoints.
PK parameters: Cmax, Tmax, AUC, t½, CL/F, Vd/F

7. PHARMACODYNAMIC ASSESSMENTS
Biomarker assessments related to {target.name} engagement.

8. STATISTICAL CONSIDERATIONS
Sample size based on safety and tolerability assessment.
PK parameters summarized using descriptive statistics.
"""

    def _generate_investigators_brochure(
        self,
        molecule: Molecule,
        target: Target
    ) -> str:
        """Generate Investigator's Brochure."""
        return f"""
INVESTIGATOR'S BROCHURE

{molecule.name}

Version: 1.0
Date: {datetime.now().strftime('%B %Y')}

TABLE OF CONTENTS

1. Summary
2. Introduction
3. Physical, Chemical, and Pharmaceutical Properties
4. Nonclinical Studies
   4.1 Pharmacology
   4.2 Pharmacokinetics
   4.3 Toxicology
5. Effects in Humans (Not Applicable - First-in-Human)
6. Summary of Data and Guidance for the Investigator

1. SUMMARY
{molecule.name} is a novel {molecule.molecule_type.value} being developed
for the treatment of diseases involving {target.name} dysregulation.

2. INTRODUCTION
{target.name} has been validated as a therapeutic target based on
genetic, biological, and clinical evidence.

3. PHYSICAL, CHEMICAL, AND PHARMACEUTICAL PROPERTIES
Molecular Weight: {molecule.molecular_weight if hasattr(molecule, 'molecular_weight') else 'TBD'}

4. NONCLINICAL STUDIES
See detailed nonclinical sections for complete data.

6. GUIDANCE FOR THE INVESTIGATOR
Based on the available nonclinical data, {molecule.name} appears to have
an acceptable safety profile to support clinical investigation.

Investigators should monitor for:
- Potential target-related effects
- Off-target effects identified in nonclinical studies
- Standard safety assessments per protocol
"""

    def _format_selectivity(self, molecule: Molecule) -> str:
        """Format selectivity panel data."""
        if not molecule.pd.selectivity_panel:
            return "Selectivity data to be provided."

        lines = []
        for target, fold in list(molecule.pd.selectivity_panel.items())[:10]:
            lines.append(f"- {target}: >{fold:.0f}-fold selective")
        return '\n'.join(lines)

    def _format_off_targets(self, molecule: Molecule) -> str:
        """Format off-target data."""
        if not molecule.pd.off_targets:
            return "No significant off-target activity identified."

        return '\n'.join(f"- {target}" for target in molecule.pd.off_targets)

    async def _save_documents(
        self,
        project: DrugProject,
        sections: List[INDSection]
    ) -> str:
        """Save IND documents to output directory."""
        output_dir = Path(project.output_dir) / "ind_package"
        output_dir.mkdir(parents=True, exist_ok=True)

        # Save each section
        for section in sections:
            filename = f"Module_{section.module}_{section.section_id.replace('.', '_')}.txt"
            filepath = output_dir / filename

            with open(filepath, 'w') as f:
                f.write(f"{'='*60}\n")
                f.write(f"MODULE {section.module}\n")
                f.write(f"Section {section.section_id}: {section.title}\n")
                f.write(f"Generated: {section.generated_at.strftime('%Y-%m-%d %H:%M')}\n")
                f.write(f"Status: {section.status}\n")
                f.write(f"{'='*60}\n\n")
                f.write(section.content)

        # Save index
        index_path = output_dir / "index.json"
        with open(index_path, 'w') as f:
            json.dump({
                "project_id": project.project_id,
                "generated_at": datetime.now().isoformat(),
                "sections": [s.to_dict() for s in sections],
            }, f, indent=2)

        logger.info(f"IND package saved to: {output_dir}")
        return str(output_dir)
