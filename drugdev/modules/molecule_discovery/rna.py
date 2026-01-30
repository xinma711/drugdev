"""
RNA drug discovery module.

Supports:
- siRNA design
- Antisense oligonucleotides (ASO)
- mRNA therapeutics
- RNA aptamers
"""

import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any, Tuple
import asyncio
import random

from drugdev.models.molecule import RNADrug, MoleculeType, DevelopmentStage
from drugdev.models.target import Target
from drugdev.config import DrugDevConfig

logger = logging.getLogger(__name__)


# Nucleotides
NUCLEOTIDES = "ACGU"
DNA_NUCLEOTIDES = "ACGT"

# Modification patterns
MODIFICATIONS = {
    "2_O_methyl": "2'-O-Me",
    "2_fluoro": "2'-F",
    "phosphorothioate": "PS",
    "lna": "LNA",
    "morpholino": "PMO",
}


@dataclass
class RNADesignConfig:
    """Configuration for RNA drug design."""
    rna_type: str = "sirna"  # sirna, aso, mrna, aptamer
    num_candidates: int = 100

    # siRNA specific
    sirna_length: int = 21
    require_thermodynamic_asymmetry: bool = True

    # ASO specific
    aso_length: int = 20
    gapmer_design: bool = True  # 5-10-5 gapmer

    # Modification patterns
    backbone_modification: str = "phosphorothioate"
    sugar_modification: str = "2_O_methyl"

    # Delivery
    delivery_system: str = "LNP"  # LNP, GalNAc, naked

    # Constraints
    max_gc_content: float = 0.65
    min_gc_content: float = 0.35
    avoid_poly_runs: int = 4


class RNADrugGenerator:
    """
    Generates and optimizes RNA drug candidates.

    Features:
    1. siRNA design with off-target minimization
    2. ASO gapmer design
    3. mRNA optimization (codon, UTR)
    4. Aptamer SELEX simulation
    """

    # Seed regions for siRNA (positions 2-8 of guide strand)
    SEED_LENGTH = 7

    # Known off-target motifs to avoid
    OFF_TARGET_MOTIFS = [
        "AAAA", "UUUU", "GGGG", "CCCC",  # Poly runs
        "GCGC", "CGCG",  # Self-complementary
    ]

    def __init__(self, config: Optional[DrugDevConfig] = None):
        """Initialize RNA drug generator."""
        self.config = config or DrugDevConfig()

    async def generate_rna_drugs(
        self,
        target: Target,
        target_mrna: Optional[str] = None,
        design_config: Optional[RNADesignConfig] = None
    ) -> List[RNADrug]:
        """
        Generate RNA drug candidates.

        Args:
            target: Target gene/protein
            target_mrna: Target mRNA sequence
            design_config: Design parameters

        Returns:
            List of generated RNADrug candidates
        """
        config = design_config or RNADesignConfig()
        logger.info(f"Generating {config.num_candidates} {config.rna_type} "
                   f"candidates for {target.name}")

        drugs = []

        if config.rna_type == "sirna":
            drugs = await self._design_sirna(target, target_mrna, config)
        elif config.rna_type == "aso":
            drugs = await self._design_aso(target, target_mrna, config)
        elif config.rna_type == "aptamer":
            drugs = await self._design_aptamer(target, config)
        elif config.rna_type == "mrna":
            drugs = await self._design_mrna(target, config)

        # Apply modifications
        for drug in drugs:
            drug.target_id = target.target_id
            drug.backbone_modification = config.backbone_modification
            drug.delivery_system = config.delivery_system
            self._apply_modifications(drug, config)
            self._calculate_properties(drug)

        # Score and rank
        drugs.sort(key=lambda d: d.knockdown_efficiency or 0, reverse=True)

        logger.info(f"Generated {len(drugs)} RNA drug candidates")
        return drugs

    async def _design_sirna(
        self,
        target: Target,
        target_mrna: Optional[str],
        config: RNADesignConfig
    ) -> List[RNADrug]:
        """Design siRNA molecules."""
        drugs = []

        # Use target mRNA or generate placeholder
        if not target_mrna:
            target_mrna = self._generate_placeholder_mrna(1000)

        # Find valid target sites
        sites = self._find_sirna_target_sites(target_mrna, config)

        for i, site in enumerate(sites[:config.num_candidates]):
            # Design sense and antisense strands
            antisense = site  # Guide strand
            sense = self._get_complement(antisense)  # Passenger strand

            # Add overhangs (dTdT)
            antisense_with_overhang = antisense + "UU"
            sense_with_overhang = sense + "UU"

            drug = RNADrug(
                name=f"siRNA_{i+1}",
                rna_type="sirna",
                sequence=antisense,
                sense_strand=sense_with_overhang,
                antisense_strand=antisense_with_overhang,
                target_sequence=site,
                source="sirna_design",
            )

            # Calculate efficacy prediction
            drug.knockdown_efficiency = self._predict_sirna_efficacy(drug, config)
            drug.specificity_score = self._check_off_targets(drug, target_mrna)

            drugs.append(drug)

        return drugs

    async def _design_aso(
        self,
        target: Target,
        target_mrna: Optional[str],
        config: RNADesignConfig
    ) -> List[RNADrug]:
        """Design antisense oligonucleotides."""
        drugs = []

        if not target_mrna:
            target_mrna = self._generate_placeholder_mrna(1000)

        # Find target sites for ASO
        sites = self._find_aso_target_sites(target_mrna, config)

        for i, site in enumerate(sites[:config.num_candidates]):
            # Design antisense sequence
            aso_sequence = self._get_complement(site)

            drug = RNADrug(
                name=f"ASO_{i+1}",
                rna_type="aso",
                sequence=aso_sequence,
                target_sequence=site,
                source="aso_design",
            )

            # Apply gapmer design if configured
            if config.gapmer_design:
                drug.modifications = self._apply_gapmer_pattern(drug, "5-10-5")

            drug.knockdown_efficiency = self._predict_aso_efficacy(drug)
            drugs.append(drug)

        return drugs

    async def _design_aptamer(
        self,
        target: Target,
        config: RNADesignConfig
    ) -> List[RNADrug]:
        """Design RNA aptamers using SELEX-like simulation."""
        drugs = []

        # Generate initial library
        library_size = config.num_candidates * 10
        library = self._generate_aptamer_library(library_size, length=40)

        # Simulate SELEX rounds
        for round_num in range(5):
            # Score against target
            scored = [(seq, self._score_aptamer(seq, target)) for seq in library]
            scored.sort(key=lambda x: x[1], reverse=True)

            # Select top binders
            survivors = [s[0] for s in scored[:len(library) // 2]]

            # Mutate and amplify
            library = []
            for seq in survivors:
                library.append(seq)
                library.append(self._mutate_aptamer(seq))

        # Take top candidates
        for i, seq in enumerate(library[:config.num_candidates]):
            drug = RNADrug(
                name=f"APT_{i+1}",
                rna_type="aptamer",
                sequence=seq,
                source="selex_simulation",
            )

            # Predict structure and binding
            drug.secondary_structure = self._predict_structure(seq)
            self._calculate_properties(drug)

            drugs.append(drug)

        return drugs

    async def _design_mrna(
        self,
        target: Target,
        config: RNADesignConfig
    ) -> List[RNADrug]:
        """Design mRNA therapeutics."""
        drugs = []

        # Get protein sequence and optimize codons
        protein_sequence = target.sequence if target.sequence else "MAAAA" * 50

        for i in range(min(config.num_candidates, 10)):  # mRNA variants are expensive
            # Optimize codon usage
            optimized_codons = self._optimize_codons(protein_sequence, variant=i)

            # Add UTRs
            utr5 = self._design_utr5()
            utr3 = self._design_utr3()

            full_mrna = utr5 + optimized_codons + utr3

            drug = RNADrug(
                name=f"mRNA_{i+1}",
                rna_type="mrna",
                sequence=full_mrna,
                source="mrna_design",
            )

            drug.modifications = [{"type": "N1-methylpseudouridine", "positions": "all"}]
            self._calculate_properties(drug)

            drugs.append(drug)

        return drugs

    def _generate_placeholder_mrna(self, length: int) -> str:
        """Generate placeholder mRNA sequence."""
        return ''.join(random.choice(NUCLEOTIDES) for _ in range(length))

    def _find_sirna_target_sites(
        self,
        mrna: str,
        config: RNADesignConfig
    ) -> List[str]:
        """Find valid siRNA target sites in mRNA."""
        sites = []
        length = config.sirna_length

        for i in range(len(mrna) - length):
            site = mrna[i:i + length]

            # Check GC content
            gc = (site.count('G') + site.count('C')) / length
            if not (config.min_gc_content <= gc <= config.max_gc_content):
                continue

            # Check for poly runs
            has_poly = any(site.count(n * config.avoid_poly_runs) > 0
                         for n in NUCLEOTIDES)
            if has_poly:
                continue

            # Prefer sites starting with A/U (thermodynamic asymmetry)
            if config.require_thermodynamic_asymmetry:
                if site[0] not in "AU":
                    continue

            sites.append(site)

        return sites

    def _find_aso_target_sites(
        self,
        mrna: str,
        config: RNADesignConfig
    ) -> List[str]:
        """Find valid ASO target sites."""
        sites = []
        length = config.aso_length

        for i in range(len(mrna) - length):
            site = mrna[i:i + length]

            gc = (site.count('G') + site.count('C')) / length
            if not (config.min_gc_content <= gc <= config.max_gc_content):
                continue

            sites.append(site)

        return sites[:config.num_candidates * 2]

    def _get_complement(self, sequence: str) -> str:
        """Get complementary RNA sequence."""
        complement_map = {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}
        return ''.join(complement_map.get(n, n) for n in sequence[::-1])

    def _predict_sirna_efficacy(
        self,
        drug: RNADrug,
        config: RNADesignConfig
    ) -> float:
        """Predict siRNA knockdown efficiency."""
        score = 0.5  # Base score

        seq = drug.antisense_strand or drug.sequence

        # Thermodynamic asymmetry
        if seq[0] in "AU":
            score += 0.1
        if seq[-2] in "GC":  # Position 19
            score += 0.1

        # GC content
        gc = (seq.count('G') + seq.count('C')) / len(seq)
        if 0.3 <= gc <= 0.5:
            score += 0.1

        # Low internal stability at positions 15-19
        end_region = seq[-5:-1] if len(seq) > 5 else seq
        end_gc = (end_region.count('G') + end_region.count('C')) / len(end_region)
        if end_gc < 0.5:
            score += 0.1

        # Add some randomness for simulation
        score += random.uniform(-0.1, 0.1)

        return min(1.0, max(0.0, score))

    def _check_off_targets(self, drug: RNADrug, transcriptome: str) -> float:
        """Check for potential off-targets."""
        seed = drug.sequence[1:8] if len(drug.sequence) > 8 else drug.sequence

        # Count seed matches in transcriptome (simplified)
        matches = transcriptome.count(seed)

        # Fewer matches = higher specificity
        if matches <= 1:
            return 1.0
        elif matches <= 5:
            return 0.8
        elif matches <= 10:
            return 0.6
        else:
            return 0.3

    def _predict_aso_efficacy(self, drug: RNADrug) -> float:
        """Predict ASO knockdown efficiency."""
        return 0.6 + random.uniform(-0.2, 0.3)

    def _apply_gapmer_pattern(
        self,
        drug: RNADrug,
        pattern: str
    ) -> List[Dict[str, Any]]:
        """Apply gapmer modification pattern (e.g., 5-10-5)."""
        wings, gap, _ = pattern.split('-')
        wings, gap = int(wings), int(gap)

        return [
            {"type": "LNA", "positions": list(range(wings))},
            {"type": "DNA", "positions": list(range(wings, wings + gap))},
            {"type": "LNA", "positions": list(range(wings + gap, 2 * wings + gap))},
        ]

    def _generate_aptamer_library(
        self,
        size: int,
        length: int
    ) -> List[str]:
        """Generate random aptamer library."""
        return [''.join(random.choice(NUCLEOTIDES) for _ in range(length))
                for _ in range(size)]

    def _score_aptamer(self, sequence: str, target: Target) -> float:
        """Score aptamer binding to target (simulated)."""
        # Simple scoring based on sequence composition
        score = 0.5

        # G-rich sequences can form G-quadruplexes
        g_content = sequence.count('G') / len(sequence)
        if g_content > 0.25:
            score += 0.2

        # Some structural diversity
        score += len(set(sequence)) / len(NUCLEOTIDES) * 0.2

        return score + random.uniform(-0.2, 0.2)

    def _mutate_aptamer(self, sequence: str) -> str:
        """Mutate aptamer sequence."""
        seq_list = list(sequence)
        mutations = random.randint(1, 3)

        for _ in range(mutations):
            pos = random.randint(0, len(seq_list) - 1)
            seq_list[pos] = random.choice(NUCLEOTIDES)

        return ''.join(seq_list)

    def _predict_structure(self, sequence: str) -> str:
        """Predict RNA secondary structure (placeholder)."""
        # Would use RNAfold or similar
        return "." * len(sequence)

    def _optimize_codons(self, protein_seq: str, variant: int = 0) -> str:
        """Optimize codon usage for expression."""
        # Simplified codon optimization
        codon_table = {
            'A': ['GCU', 'GCC', 'GCA', 'GCG'],
            'R': ['CGU', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
            'N': ['AAU', 'AAC'],
            'D': ['GAU', 'GAC'],
            'C': ['UGU', 'UGC'],
            'Q': ['CAA', 'CAG'],
            'E': ['GAA', 'GAG'],
            'G': ['GGU', 'GGC', 'GGA', 'GGG'],
            'H': ['CAU', 'CAC'],
            'I': ['AUU', 'AUC', 'AUA'],
            'L': ['UUA', 'UUG', 'CUU', 'CUC', 'CUA', 'CUG'],
            'K': ['AAA', 'AAG'],
            'M': ['AUG'],
            'F': ['UUU', 'UUC'],
            'P': ['CCU', 'CCC', 'CCA', 'CCG'],
            'S': ['UCU', 'UCC', 'UCA', 'UCG', 'AGU', 'AGC'],
            'T': ['ACU', 'ACC', 'ACA', 'ACG'],
            'W': ['UGG'],
            'Y': ['UAU', 'UAC'],
            'V': ['GUU', 'GUC', 'GUA', 'GUG'],
        }

        codons = []
        for aa in protein_seq:
            options = codon_table.get(aa, ['NNN'])
            # Use variant to select different codons
            codon = options[(variant + hash(aa)) % len(options)]
            codons.append(codon)

        return ''.join(codons)

    def _design_utr5(self) -> str:
        """Design 5' UTR for mRNA."""
        # Include Kozak sequence
        return "GGGAAAUAAGAGAGAAAAGAAGAGUAAGAAGAAAUAUAAGACCCC"

    def _design_utr3(self) -> str:
        """Design 3' UTR for mRNA."""
        # Include stability elements
        return "UGAUAAUAGGCUGGAGCCUCGGUGGCCUAGCUUCUUGCCCCUUGGG" + \
               "A" * 100  # Poly-A tail

    def _apply_modifications(
        self,
        drug: RNADrug,
        config: RNADesignConfig
    ) -> None:
        """Apply chemical modifications to RNA drug."""
        if not drug.modifications:
            drug.modifications = []

        # Add backbone modification
        if config.backbone_modification:
            drug.modifications.append({
                "type": config.backbone_modification,
                "positions": "all",
            })

        # Add sugar modification
        if config.sugar_modification:
            drug.sugar_modification = MODIFICATIONS.get(
                config.sugar_modification,
                config.sugar_modification
            )

    def _calculate_properties(self, drug: RNADrug) -> None:
        """Calculate RNA drug properties."""
        seq = drug.sequence or ""
        drug.length = len(seq)

        # GC content
        if seq:
            drug.gc_content = (seq.count('G') + seq.count('C')) / len(seq)
        else:
            drug.gc_content = 0.5

        # Molecular weight (average nucleotide MW ≈ 330 Da)
        drug.molecular_weight = len(seq) * 330.0

        # Melting temperature (simplified)
        drug.tm = 4 * (seq.count('G') + seq.count('C')) + \
                  2 * (seq.count('A') + seq.count('U'))

        # Stability (modified RNA is more stable)
        base_stability = 2.0  # hours
        if drug.backbone_modification:
            base_stability *= 2
        if drug.sugar_modification:
            base_stability *= 1.5

        drug.serum_stability = base_stability + random.uniform(-0.5, 0.5)
        drug.nuclease_stability = base_stability + random.uniform(-0.5, 0.5)

        # Overall scores
        drug.efficacy_score = drug.knockdown_efficiency or 0.5
        drug.safety_score = drug.specificity_score or 0.7
        drug.overall_score = (drug.efficacy_score * 0.5 +
                             drug.safety_score * 0.3 +
                             min(drug.serum_stability / 10, 0.2))
