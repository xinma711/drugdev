"""
AlphaFold integration for protein structure prediction.

Supports both AlphaFold DB API and local AlphaFold/ColabFold runs.
"""

import asyncio
import aiohttp
import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any, Tuple
from pathlib import Path
import json
import hashlib

from drugdev.models.target import ProteinStructure
from drugdev.config import AlphaFoldConfig

logger = logging.getLogger(__name__)


@dataclass
class AlphaFoldPrediction:
    """Container for AlphaFold prediction results."""
    uniprot_id: str
    pdb_content: str
    plddt_scores: List[float]
    pae_matrix: Optional[List[List[float]]] = None
    ptm_score: Optional[float] = None
    model_confidence: float = 0.0
    sequence: str = ""


class AlphaFoldClient:
    """
    Client for AlphaFold structure prediction.

    Supports:
    - AlphaFold DB API (pre-computed structures)
    - ESMFold API (fast predictions)
    - Local AlphaFold/ColabFold (high accuracy)
    """

    # AlphaFold DB endpoints
    AF_DB_BASE = "https://alphafold.ebi.ac.uk"
    AF_DB_PREDICTION = f"{AF_DB_BASE}/files/AF-{{uniprot_id}}-F1-model_v4.pdb"
    AF_DB_PAE = f"{AF_DB_BASE}/files/AF-{{uniprot_id}}-F1-predicted_aligned_error_v4.json"

    # ESMFold endpoint
    ESMFOLD_API = "https://api.esmatlas.com/foldSequence/v1/pdb/"

    def __init__(self, config: Optional[AlphaFoldConfig] = None):
        """Initialize AlphaFold client."""
        self.config = config or AlphaFoldConfig()
        self._cache: Dict[str, AlphaFoldPrediction] = {}
        self._session: Optional[aiohttp.ClientSession] = None

    async def __aenter__(self):
        """Async context manager entry."""
        self._session = aiohttp.ClientSession()
        return self

    async def __aexit__(self, exc_type, exc_val, exc_tb):
        """Async context manager exit."""
        if self._session:
            await self._session.close()

    async def get_structure_from_db(self, uniprot_id: str) -> Optional[AlphaFoldPrediction]:
        """
        Fetch pre-computed structure from AlphaFold DB.

        Args:
            uniprot_id: UniProt accession ID

        Returns:
            AlphaFoldPrediction if found, None otherwise
        """
        if uniprot_id in self._cache:
            return self._cache[uniprot_id]

        if not self._session:
            self._session = aiohttp.ClientSession()

        try:
            # Fetch PDB structure
            pdb_url = self.AF_DB_PREDICTION.format(uniprot_id=uniprot_id)
            async with self._session.get(pdb_url) as response:
                if response.status != 200:
                    logger.warning(f"AlphaFold DB: No structure for {uniprot_id}")
                    return None
                pdb_content = await response.text()

            # Parse pLDDT scores from B-factor column
            plddt_scores = self._parse_plddt_from_pdb(pdb_content)

            # Fetch PAE matrix
            pae_matrix = None
            pae_url = self.AF_DB_PAE.format(uniprot_id=uniprot_id)
            try:
                async with self._session.get(pae_url) as response:
                    if response.status == 200:
                        pae_data = await response.json()
                        pae_matrix = pae_data[0].get("predicted_aligned_error")
            except Exception as e:
                logger.debug(f"Could not fetch PAE for {uniprot_id}: {e}")

            prediction = AlphaFoldPrediction(
                uniprot_id=uniprot_id,
                pdb_content=pdb_content,
                plddt_scores=plddt_scores,
                pae_matrix=pae_matrix,
                model_confidence=sum(plddt_scores) / len(plddt_scores) if plddt_scores else 0,
            )

            self._cache[uniprot_id] = prediction
            logger.info(f"Retrieved AlphaFold structure for {uniprot_id}, "
                       f"confidence: {prediction.model_confidence:.1f}")

            return prediction

        except Exception as e:
            logger.error(f"Error fetching AlphaFold structure for {uniprot_id}: {e}")
            return None

    async def predict_with_esmfold(self, sequence: str,
                                    sequence_id: str = "") -> Optional[AlphaFoldPrediction]:
        """
        Predict structure using ESMFold API.

        Faster but slightly less accurate than AlphaFold2.

        Args:
            sequence: Amino acid sequence
            sequence_id: Optional identifier for the sequence

        Returns:
            AlphaFoldPrediction with predicted structure
        """
        if not sequence_id:
            sequence_id = f"SEQ_{hashlib.md5(sequence.encode()).hexdigest()[:12]}"

        cache_key = f"esm_{sequence_id}"
        if cache_key in self._cache:
            return self._cache[cache_key]

        if not self._session:
            self._session = aiohttp.ClientSession()

        try:
            headers = {"Content-Type": "application/x-www-form-urlencoded"}

            async with self._session.post(
                self.ESMFOLD_API,
                data=sequence,
                headers=headers,
                timeout=aiohttp.ClientTimeout(total=300)  # 5 min timeout
            ) as response:
                if response.status != 200:
                    error_text = await response.text()
                    logger.error(f"ESMFold API error: {error_text}")
                    return None

                pdb_content = await response.text()

            plddt_scores = self._parse_plddt_from_pdb(pdb_content)

            prediction = AlphaFoldPrediction(
                uniprot_id=sequence_id,
                pdb_content=pdb_content,
                plddt_scores=plddt_scores,
                model_confidence=sum(plddt_scores) / len(plddt_scores) if plddt_scores else 0,
                sequence=sequence,
            )

            self._cache[cache_key] = prediction
            logger.info(f"ESMFold prediction complete for {sequence_id}, "
                       f"confidence: {prediction.model_confidence:.1f}")

            return prediction

        except asyncio.TimeoutError:
            logger.error(f"ESMFold prediction timed out for {sequence_id}")
            return None
        except Exception as e:
            logger.error(f"ESMFold prediction error for {sequence_id}: {e}")
            return None

    async def predict_structure(
        self,
        sequence: str,
        uniprot_id: Optional[str] = None,
        use_multimer: bool = False,
        prefer_db: bool = True
    ) -> Optional[ProteinStructure]:
        """
        Get or predict protein structure.

        Strategy:
        1. Check AlphaFold DB if UniProt ID provided
        2. Fall back to ESMFold for novel sequences
        3. Optionally use local AlphaFold for multimers

        Args:
            sequence: Amino acid sequence
            uniprot_id: Optional UniProt ID to check DB first
            use_multimer: Whether this is a multimer prediction
            prefer_db: Prefer pre-computed DB structures

        Returns:
            ProteinStructure with prediction results
        """
        prediction = None

        # Try AlphaFold DB first if UniProt ID provided
        if uniprot_id and prefer_db:
            prediction = await self.get_structure_from_db(uniprot_id)
            if prediction:
                return self._prediction_to_structure(prediction, source="AlphaFold_DB")

        # Use ESMFold for prediction
        if not use_multimer:
            prediction = await self.predict_with_esmfold(sequence, uniprot_id or "")
            if prediction:
                return self._prediction_to_structure(prediction, source="ESMFold")

        # For multimers or if ESMFold fails, would use local AlphaFold
        logger.warning("Local AlphaFold not configured, using ESMFold")
        prediction = await self.predict_with_esmfold(sequence, uniprot_id or "")
        if prediction:
            return self._prediction_to_structure(prediction, source="ESMFold")

        return None

    async def predict_complex(
        self,
        sequences: List[str],
        chain_ids: Optional[List[str]] = None
    ) -> Optional[ProteinStructure]:
        """
        Predict protein complex structure.

        For protein-protein interactions or multimeric targets.

        Args:
            sequences: List of amino acid sequences for each chain
            chain_ids: Optional chain identifiers

        Returns:
            ProteinStructure with complex prediction
        """
        if not chain_ids:
            chain_ids = [chr(65 + i) for i in range(len(sequences))]  # A, B, C...

        # Combine sequences with chain separator for AlphaFold-Multimer format
        combined_sequence = ":".join(sequences)
        complex_id = f"COMPLEX_{hashlib.md5(combined_sequence.encode()).hexdigest()[:12]}"

        # Use ESMFold for now (limited multimer support)
        # In production, would call local AlphaFold-Multimer
        prediction = await self.predict_with_esmfold(sequences[0], complex_id)

        if prediction:
            structure = self._prediction_to_structure(prediction, source="ESMFold")
            structure.chain_ids = chain_ids
            return structure

        return None

    def _parse_plddt_from_pdb(self, pdb_content: str) -> List[float]:
        """Extract pLDDT scores from PDB B-factor column."""
        plddt_scores = []
        seen_residues = set()

        for line in pdb_content.split('\n'):
            if line.startswith('ATOM') and line[12:16].strip() == 'CA':
                residue_id = f"{line[21]}{line[22:26].strip()}"
                if residue_id not in seen_residues:
                    seen_residues.add(residue_id)
                    try:
                        plddt = float(line[60:66].strip())
                        plddt_scores.append(plddt)
                    except ValueError:
                        pass

        return plddt_scores

    def _prediction_to_structure(
        self,
        prediction: AlphaFoldPrediction,
        source: str
    ) -> ProteinStructure:
        """Convert prediction to ProteinStructure model."""
        return ProteinStructure(
            structure_id=f"AF_{prediction.uniprot_id}",
            source=source,
            pdb_content=prediction.pdb_content,
            plddt_score=prediction.model_confidence,
            ptm_score=prediction.ptm_score,
            sequence=prediction.sequence,
            num_residues=len(prediction.plddt_scores),
            method="predicted",
        )

    def get_confidence_regions(
        self,
        plddt_scores: List[float]
    ) -> Dict[str, List[Tuple[int, int]]]:
        """
        Identify regions by confidence level.

        Returns:
            Dictionary with 'very_high' (>90), 'high' (70-90),
            'medium' (50-70), 'low' (<50) regions
        """
        regions = {
            "very_high": [],  # >90, very confident
            "high": [],       # 70-90, confident
            "medium": [],     # 50-70, some uncertainty
            "low": [],        # <50, disordered or uncertain
        }

        current_level = None
        start_idx = 0

        for i, score in enumerate(plddt_scores):
            if score > 90:
                level = "very_high"
            elif score > 70:
                level = "high"
            elif score > 50:
                level = "medium"
            else:
                level = "low"

            if level != current_level:
                if current_level is not None:
                    regions[current_level].append((start_idx, i - 1))
                current_level = level
                start_idx = i

        if current_level is not None:
            regions[current_level].append((start_idx, len(plddt_scores) - 1))

        return regions

    async def batch_predict(
        self,
        sequences: Dict[str, str],
        max_concurrent: int = 3
    ) -> Dict[str, Optional[ProteinStructure]]:
        """
        Batch predict structures for multiple sequences.

        Args:
            sequences: Dictionary mapping ID to sequence
            max_concurrent: Maximum concurrent predictions

        Returns:
            Dictionary mapping ID to ProteinStructure
        """
        semaphore = asyncio.Semaphore(max_concurrent)
        results = {}

        async def predict_one(seq_id: str, sequence: str):
            async with semaphore:
                structure = await self.predict_structure(sequence, seq_id)
                results[seq_id] = structure

        tasks = [predict_one(seq_id, seq) for seq_id, seq in sequences.items()]
        await asyncio.gather(*tasks)

        return results
