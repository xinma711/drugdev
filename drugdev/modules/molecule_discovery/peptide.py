"""
Peptide drug discovery module.

Supports:
- Linear peptides
- Cyclic peptides
- Stapled peptides
- Cell-penetrating peptides
- Peptide macrocycles
"""

import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any
import asyncio
import random

from drugdev.models.molecule import Peptide, DevelopmentStage
from drugdev.models.target import Target, BindingSite
from drugdev.config import DrugDevConfig

logger = logging.getLogger(__name__)


# Standard amino acids
AMINO_ACIDS = list("ACDEFGHIKLMNPQRSTVWY")

# Properties
HYDROPHOBIC_AA = set("AVILMFYWP")
POLAR_AA = set("STNQHC")
CHARGED_POS_AA = set("KRH")
CHARGED_NEG_AA = set("DE")
AROMATIC_AA = set("FYW")

# Non-natural amino acids for enhanced stability
NON_NATURAL_AA = ["Aib", "Nal", "Dab", "Orn", "Cit", "hArg", "Nle"]


@dataclass
class PeptideDesignConfig:
    """Configuration for peptide design."""
    min_length: int = 5
    max_length: int = 40
    allow_cyclic: bool = True
    allow_stapled: bool = True
    allow_non_natural: bool = True
    n_terminal_modification: str = "acetyl"  # free, acetyl, formyl
    c_terminal_modification: str = "amide"   # free, amide
    require_cell_penetrating: bool = False
    target_stability: float = 2.0  # hours in plasma
    num_peptides: int = 100


class PeptideGenerator:
    """
    Generates and optimizes peptide drug candidates.

    Strategies:
    1. Target-based design from binding interface
    2. Library design with diversity
    3. Cell-penetrating peptide design
    4. Stapled peptide generation
    5. Phage display simulation
    """

    # CPP sequences for cell penetration
    CPP_MOTIFS = [
        "RKKRRQRRR",   # TAT
        "RQIKIWFQNRRMKWKK",  # Penetratin
        "GRKKRRQRRRPPQ",     # TAT extended
        "RLWMRWYSPRTRAYG",   # Transportan
    ]

    # Stabilizing modifications
    STAPLE_POSITIONS = [(3, 7), (4, 8), (4, 11)]  # i, i+4 or i, i+7

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize peptide generator."""
        self.config = config or DrugDevConfig()

    async def generate_peptides(
        self,
        target: Target,
        binding_site: Optional[BindingSite] = None,
        design_config: Optional[PeptideDesignConfig] = None,
        epitope_sequence: Optional[str] = None
    ) -> List[Peptide]:
        """
        Generate peptide candidates for a target.

        Args:
            target: Target protein
            binding_site: Binding site information
            design_config: Peptide design parameters
            epitope_sequence: Known epitope/binding sequence

        Returns:
            List of generated Peptide candidates
        """
        config = design_config or PeptideDesignConfig()
        logger.info(f"Generating {config.num_peptides} peptides for {target.name}")

        peptides = []

        # Strategy 1: Interface-based design
        if epitope_sequence:
            interface_peptides = await self._design_from_interface(
                epitope_sequence, config.num_peptides // 3
            )
            peptides.extend(interface_peptides)

        # Strategy 2: De novo design based on binding site
        if binding_site:
            designed = await self._design_for_binding_site(
                binding_site, config.num_peptides // 3
            )
            peptides.extend(designed)

        # Strategy 3: Random library with constraints
        library = await self._generate_library(config, config.num_peptides // 3)
        peptides.extend(library)

        # Apply modifications
        for pep in peptides:
            pep.target_id = target.target_id
            pep.n_terminal = config.n_terminal_modification
            pep.c_terminal = config.c_terminal_modification

            # Calculate properties
            self._calculate_properties(pep)

        # Generate cyclic variants if allowed
        if config.allow_cyclic:
            cyclic = await self._generate_cyclic_variants(
                peptides[:20], config
            )
            peptides.extend(cyclic)

        # Add stapled variants if allowed
        if config.allow_stapled:
            stapled = await self._generate_stapled_variants(
                peptides[:20], config
            )
            peptides.extend(stapled)

        # Add CPP if required
        if config.require_cell_penetrating:
            for pep in peptides:
                if not pep.cell_penetrating:
                    self._add_cpp_motif(pep)

        # Sort by stability and other scores
        peptides.sort(key=lambda p: p.plasma_stability or 0, reverse=True)

        logger.info(f"Generated {len(peptides)} peptide candidates")
        return peptides

    async def _design_from_interface(
        self,
        interface_sequence: str,
        count: int
    ) -> List[Peptide]:
        """Design peptides based on protein-protein interface."""
        peptides = []

        for i in range(count):
            # Mutate interface sequence
            seq = self._mutate_sequence(interface_sequence)

            pep = Peptide(
                sequence=seq,
                name=f"INTERFACE_{i+1}",
                source="interface_design",
            )
            peptides.append(pep)

        return peptides

    async def _design_for_binding_site(
        self,
        binding_site: BindingSite,
        count: int
    ) -> List[Peptide]:
        """Design peptides optimized for binding site properties."""
        peptides = []

        for i in range(count):
            seq = self._design_for_site_properties(binding_site)

            pep = Peptide(
                sequence=seq,
                name=f"SITE_OPT_{i+1}",
                source="binding_site_design",
                binding_site_id=binding_site.site_id,
            )
            peptides.append(pep)

        return peptides

    async def _generate_library(
        self,
        config: PeptideDesignConfig,
        count: int
    ) -> List[Peptide]:
        """Generate diverse peptide library."""
        peptides = []

        for i in range(count):
            length = random.randint(config.min_length, config.max_length)
            seq = self._generate_random_sequence(length, config.allow_non_natural)

            pep = Peptide(
                sequence=seq,
                name=f"LIB_{i+1}",
                source="library_design",
            )
            peptides.append(pep)

        return peptides

    async def _generate_cyclic_variants(
        self,
        linear_peptides: List[Peptide],
        config: PeptideDesignConfig
    ) -> List[Peptide]:
        """Generate cyclic variants of linear peptides."""
        cyclic = []

        for pep in linear_peptides:
            # Head-to-tail cyclization
            cyclic_pep = Peptide(
                sequence=pep.sequence,
                name=f"{pep.name}_CYC",
                source="cyclization",
                is_cyclic=True,
            )

            # Add Cys-Cys if not present
            if pep.sequence.count('C') < 2:
                cyclic_pep.sequence = f"C{pep.sequence}C"
                cyclic_pep.disulfide_bonds = [(0, len(cyclic_pep.sequence) - 1)]

            cyclic.append(cyclic_pep)

        return cyclic

    async def _generate_stapled_variants(
        self,
        peptides: List[Peptide],
        config: PeptideDesignConfig
    ) -> List[Peptide]:
        """Generate stapled peptide variants for enhanced helicity."""
        stapled = []

        for pep in peptides:
            if len(pep.sequence) >= 8:
                stapled_pep = Peptide(
                    sequence=pep.sequence,
                    name=f"{pep.name}_STAPLED",
                    source="stapling",
                    modifications=[{
                        "type": "hydrocarbon_staple",
                        "positions": random.choice(self.STAPLE_POSITIONS),
                    }],
                )
                stapled.append(stapled_pep)

        return stapled

    def _mutate_sequence(self, sequence: str) -> str:
        """Introduce mutations to a sequence."""
        seq_list = list(sequence)
        num_mutations = random.randint(1, len(sequence) // 4)

        for _ in range(num_mutations):
            pos = random.randint(0, len(seq_list) - 1)
            seq_list[pos] = random.choice(AMINO_ACIDS)

        return ''.join(seq_list)

    def _design_for_site_properties(self, binding_site: BindingSite) -> str:
        """Design sequence based on binding site properties."""
        length = random.randint(8, 20)
        sequence = []

        for _ in range(length):
            # Bias selection based on site properties
            if random.random() < binding_site.hydrophobicity:
                aa = random.choice(list(HYDROPHOBIC_AA))
            elif random.random() < binding_site.polarity:
                aa = random.choice(list(POLAR_AA))
            elif binding_site.charge > 0:
                aa = random.choice(list(CHARGED_NEG_AA))  # Complementary
            elif binding_site.charge < 0:
                aa = random.choice(list(CHARGED_POS_AA))
            else:
                aa = random.choice(AMINO_ACIDS)
            sequence.append(aa)

        return ''.join(sequence)

    def _generate_random_sequence(
        self,
        length: int,
        allow_non_natural: bool
    ) -> str:
        """Generate random peptide sequence."""
        pool = AMINO_ACIDS.copy()
        if allow_non_natural:
            pool.extend(NON_NATURAL_AA)

        return ''.join(random.choice(pool) for _ in range(length))

    def _calculate_properties(self, peptide: Peptide) -> None:
        """Calculate peptide properties."""
        seq = peptide.sequence
        peptide.length = len(seq)

        # Molecular weight (average amino acid MW ≈ 110 Da)
        peptide.molecular_weight = len(seq) * 110.0

        # Isoelectric point (simplified)
        pos = sum(1 for aa in seq if aa in CHARGED_POS_AA)
        neg = sum(1 for aa in seq if aa in CHARGED_NEG_AA)
        peptide.net_charge = pos - neg
        peptide.isoelectric_point = 7.0 + (pos - neg) * 0.5

        # Hydrophobicity (Kyte-Doolittle simplified)
        hydrophobic_count = sum(1 for aa in seq if aa in HYDROPHOBIC_AA)
        peptide.hydrophobicity = hydrophobic_count / len(seq)

        # Instability index (simplified)
        peptide.instability_index = 40.0 - peptide.hydrophobicity * 20

        # Aliphatic index
        aliphatic_aa = set("AVILM")
        peptide.aliphatic_index = sum(1 for aa in seq if aa in aliphatic_aa) / len(seq) * 100

        # Plasma stability (simplified prediction)
        stability = 1.0
        if peptide.is_cyclic:
            stability *= 2.0
        if peptide.modifications:
            stability *= 1.5
        if peptide.n_terminal == "acetyl":
            stability *= 1.3
        if peptide.c_terminal == "amide":
            stability *= 1.3
        peptide.plasma_stability = stability + random.uniform(-0.5, 0.5)

        # Cell penetrating peptide score
        cpp_score = 0.0
        arg_count = seq.count('R') + seq.count('K')
        if arg_count >= 4:
            cpp_score += 0.3
        if peptide.hydrophobicity > 0.3:
            cpp_score += 0.2
        if len(seq) < 30:
            cpp_score += 0.2
        peptide.cpp_score = min(1.0, cpp_score + random.uniform(0, 0.3))
        peptide.cell_penetrating = peptide.cpp_score > 0.5

    def _add_cpp_motif(self, peptide: Peptide) -> None:
        """Add cell-penetrating peptide motif."""
        cpp = random.choice(self.CPP_MOTIFS)
        peptide.sequence = cpp + peptide.sequence
        peptide.cell_penetrating = True
        peptide.cpp_score = 0.8

    async def optimize_peptide(
        self,
        peptide: Peptide,
        optimization_goals: Dict[str, Any]
    ) -> List[Peptide]:
        """
        Optimize a lead peptide.

        Args:
            peptide: Starting peptide
            optimization_goals: Properties to optimize

        Returns:
            List of optimized variants
        """
        logger.info(f"Optimizing peptide {peptide.name}")

        variants = []

        # Alanine scanning
        ala_scan = self._alanine_scan(peptide)
        variants.extend(ala_scan)

        # Point mutations
        mutations = self._generate_mutations(peptide, 20)
        variants.extend(mutations)

        # Terminal modifications
        terminal_mods = self._modify_terminals(peptide)
        variants.extend(terminal_mods)

        # Calculate properties
        for v in variants:
            self._calculate_properties(v)
            self._score_variant(v, optimization_goals)

        variants.sort(key=lambda p: p.overall_score, reverse=True)
        return variants[:10]

    def _alanine_scan(self, peptide: Peptide) -> List[Peptide]:
        """Perform alanine scanning."""
        variants = []
        for i, aa in enumerate(peptide.sequence):
            if aa != 'A':
                new_seq = peptide.sequence[:i] + 'A' + peptide.sequence[i+1:]
                variant = Peptide(
                    sequence=new_seq,
                    name=f"{peptide.name}_A{i+1}",
                    source="alanine_scan",
                )
                variants.append(variant)
        return variants

    def _generate_mutations(self, peptide: Peptide, count: int) -> List[Peptide]:
        """Generate point mutation variants."""
        variants = []
        for i in range(count):
            new_seq = self._mutate_sequence(peptide.sequence)
            variant = Peptide(
                sequence=new_seq,
                name=f"{peptide.name}_MUT_{i+1}",
                source="mutation",
            )
            variants.append(variant)
        return variants

    def _modify_terminals(self, peptide: Peptide) -> List[Peptide]:
        """Generate terminal modification variants."""
        variants = []

        # Different N-terminal modifications
        for n_term in ["free", "acetyl", "formyl", "pyroglutamate"]:
            variant = Peptide(
                sequence=peptide.sequence,
                name=f"{peptide.name}_{n_term}",
                source="terminal_modification",
                n_terminal=n_term,
                c_terminal=peptide.c_terminal,
            )
            variants.append(variant)

        return variants

    def _score_variant(
        self,
        peptide: Peptide,
        goals: Dict[str, Any]
    ) -> None:
        """Score variant against optimization goals."""
        score = 0.0

        if "min_stability" in goals:
            if peptide.plasma_stability >= goals["min_stability"]:
                score += 0.3
        if "require_cpp" in goals and goals["require_cpp"]:
            if peptide.cell_penetrating:
                score += 0.3
        if "max_length" in goals:
            if peptide.length <= goals["max_length"]:
                score += 0.2
        if "min_hydrophobicity" in goals:
            if peptide.hydrophobicity >= goals["min_hydrophobicity"]:
                score += 0.2

        peptide.overall_score = score
