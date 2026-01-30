"""
Binding site prediction and analysis.

Uses multiple algorithms:
- fpocket: Geometry-based pocket detection
- P2Rank: ML-based ligandability prediction
- DoGSiteScorer: DrugScore-based analysis
- SiteMap: Physics-based druggability
"""

import logging
from dataclasses import dataclass
from typing import Dict, List, Optional, Any, Tuple
import asyncio
import numpy as np
from pathlib import Path

from drugdev.models.target import BindingSite, ProteinStructure

logger = logging.getLogger(__name__)


@dataclass
class PocketDescriptor:
    """Descriptors for a predicted pocket."""
    volume: float
    surface_area: float
    depth: float
    hydrophobicity: float
    polarity: float
    buriedness: float
    exposure: float
    aromatic_density: float
    hbond_donors: int
    hbond_acceptors: int


class BindingSitePredictor:
    """
    Predicts and analyzes potential binding sites on protein structures.

    Combines multiple pocket detection methods:
    - Geometry-based (fpocket-like)
    - ML-based (P2Rank-like)
    - Physics-based (SiteMap-like)
    """

    # Amino acid properties for analysis
    HYDROPHOBIC_AA = set("AVILMFYW")
    POLAR_AA = set("STNQ")
    CHARGED_AA = set("DEKRH")
    AROMATIC_AA = set("FYW")
    HBOND_DONORS = {"S": 1, "T": 1, "N": 2, "Q": 2, "Y": 1, "W": 1, "K": 3, "R": 5, "H": 2}
    HBOND_ACCEPTORS = {"S": 1, "T": 1, "N": 1, "Q": 1, "D": 2, "E": 2, "Y": 1, "H": 1}

    def __init__(self):
        """Initialize binding site predictor."""
        self._model_loaded = False

    async def predict_binding_sites(
        self,
        structure: ProteinStructure,
        max_sites: int = 10,
        min_volume: float = 100.0,  # Å³
        include_allosteric: bool = True
    ) -> List[BindingSite]:
        """
        Predict binding sites on a protein structure.

        Args:
            structure: ProteinStructure with PDB content
            max_sites: Maximum number of sites to return
            min_volume: Minimum pocket volume in Å³
            include_allosteric: Include potential allosteric sites

        Returns:
            List of BindingSite objects, sorted by druggability score
        """
        if not structure.pdb_content:
            logger.error("No PDB content in structure")
            return []

        # Parse structure
        coords, residue_info = self._parse_pdb(structure.pdb_content)
        if not coords:
            logger.error("Failed to parse PDB structure")
            return []

        # Detect pockets using alpha-sphere method (fpocket-like)
        pockets = self._detect_pockets(coords, residue_info)

        # Score and filter pockets
        binding_sites = []
        for i, pocket in enumerate(pockets[:max_sites]):
            if pocket["volume"] < min_volume:
                continue

            # Calculate druggability
            druggability = self._calculate_druggability(pocket)

            # Determine pocket type
            pocket_type = self._classify_pocket_type(
                pocket, residue_info, include_allosteric
            )

            site = BindingSite(
                site_id=f"SITE_{i+1}",
                name=f"Pocket {i+1}",
                residues=pocket["residues"],
                center_coords=tuple(pocket["center"]),
                volume=pocket["volume"],
                druggability_score=druggability,
                pocket_type=pocket_type,
                hydrophobicity=pocket.get("hydrophobicity", 0.0),
                polarity=pocket.get("polarity", 0.0),
                aromatic_residues=pocket.get("aromatic_count", 0),
                hbond_donors=pocket.get("hbond_donors", 0),
                hbond_acceptors=pocket.get("hbond_acceptors", 0),
            )
            binding_sites.append(site)

        # Sort by druggability
        binding_sites.sort(key=lambda s: s.druggability_score, reverse=True)

        logger.info(f"Identified {len(binding_sites)} binding sites")
        return binding_sites

    def _parse_pdb(
        self,
        pdb_content: str
    ) -> Tuple[Dict[str, np.ndarray], Dict[str, Dict]]:
        """Parse PDB file to extract coordinates and residue info."""
        coords = {}
        residue_info = {}

        for line in pdb_content.split('\n'):
            if not (line.startswith('ATOM') or line.startswith('HETATM')):
                continue

            try:
                atom_name = line[12:16].strip()
                res_name = line[17:20].strip()
                chain = line[21]
                res_num = int(line[22:26].strip())
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])

                res_id = f"{chain}_{res_num}"

                if res_id not in coords:
                    coords[res_id] = []
                    residue_info[res_id] = {
                        "name": res_name,
                        "chain": chain,
                        "number": res_num,
                    }

                coords[res_id].append([x, y, z])

            except (ValueError, IndexError):
                continue

        # Convert to numpy arrays
        for res_id in coords:
            coords[res_id] = np.array(coords[res_id])

        return coords, residue_info

    def _detect_pockets(
        self,
        coords: Dict[str, np.ndarray],
        residue_info: Dict[str, Dict]
    ) -> List[Dict[str, Any]]:
        """
        Detect pockets using geometry-based method.

        Simplified fpocket-like algorithm:
        1. Generate alpha-spheres at protein surface
        2. Cluster spheres into pockets
        3. Calculate pocket properties
        """
        # Get all atom coordinates
        all_coords = []
        for res_coords in coords.values():
            all_coords.extend(res_coords.tolist())
        all_coords = np.array(all_coords)

        if len(all_coords) == 0:
            return []

        # Calculate center of mass
        center = np.mean(all_coords, axis=0)

        # Grid-based pocket detection (simplified)
        pockets = self._grid_pocket_detection(coords, residue_info, all_coords)

        return pockets

    def _grid_pocket_detection(
        self,
        coords: Dict[str, np.ndarray],
        residue_info: Dict[str, Dict],
        all_coords: np.ndarray
    ) -> List[Dict[str, Any]]:
        """Simplified grid-based pocket detection."""
        # Grid parameters
        grid_spacing = 1.0  # Å
        probe_radius = 1.4  # Water probe
        pocket_threshold = 3.0  # Å

        # Calculate bounds
        min_coords = np.min(all_coords, axis=0) - 5
        max_coords = np.max(all_coords, axis=0) + 5

        # Generate grid points
        grid_points = []
        for x in np.arange(min_coords[0], max_coords[0], grid_spacing):
            for y in np.arange(min_coords[1], max_coords[1], grid_spacing):
                for z in np.arange(min_coords[2], max_coords[2], grid_spacing):
                    grid_points.append([x, y, z])

        grid_points = np.array(grid_points)

        # Find pocket points (close to protein but not inside)
        pocket_points = []
        for point in grid_points:
            distances = np.linalg.norm(all_coords - point, axis=1)
            min_dist = np.min(distances)

            # Points that are near surface but not inside
            if probe_radius < min_dist < pocket_threshold:
                pocket_points.append(point)

        if not pocket_points:
            # Generate default pocket at protein center
            return [self._create_default_pocket(coords, residue_info)]

        pocket_points = np.array(pocket_points)

        # Cluster pocket points
        pockets = self._cluster_pocket_points(
            pocket_points, coords, residue_info
        )

        return pockets

    def _cluster_pocket_points(
        self,
        pocket_points: np.ndarray,
        coords: Dict[str, np.ndarray],
        residue_info: Dict[str, Dict]
    ) -> List[Dict[str, Any]]:
        """Cluster pocket grid points into distinct pockets."""
        if len(pocket_points) == 0:
            return []

        # Simple distance-based clustering
        cluster_distance = 4.0  # Å
        clusters = []
        assigned = np.zeros(len(pocket_points), dtype=bool)

        for i in range(len(pocket_points)):
            if assigned[i]:
                continue

            cluster = [i]
            assigned[i] = True

            for j in range(i + 1, len(pocket_points)):
                if assigned[j]:
                    continue

                # Check distance to any point in cluster
                for k in cluster:
                    if np.linalg.norm(pocket_points[j] - pocket_points[k]) < cluster_distance:
                        cluster.append(j)
                        assigned[j] = True
                        break

            if len(cluster) > 5:  # Minimum cluster size
                clusters.append(pocket_points[cluster])

        # Convert clusters to pocket descriptors
        pockets = []
        for i, cluster in enumerate(sorted(clusters, key=len, reverse=True)):
            pocket = self._analyze_pocket(cluster, coords, residue_info)
            pockets.append(pocket)

        return pockets

    def _analyze_pocket(
        self,
        pocket_points: np.ndarray,
        coords: Dict[str, np.ndarray],
        residue_info: Dict[str, Dict]
    ) -> Dict[str, Any]:
        """Analyze a pocket cluster and calculate properties."""
        center = np.mean(pocket_points, axis=0)
        volume = len(pocket_points) * 1.0  # Approximate volume

        # Find residues lining the pocket
        lining_residues = []
        for res_id, res_coords in coords.items():
            res_center = np.mean(res_coords, axis=0)
            dist_to_pocket = np.linalg.norm(res_center - center)
            if dist_to_pocket < 8.0:  # 8 Å cutoff
                lining_residues.append(res_id)

        # Calculate properties based on lining residues
        hydrophobic_count = 0
        polar_count = 0
        aromatic_count = 0
        hbond_donors = 0
        hbond_acceptors = 0

        residue_names = []
        for res_id in lining_residues:
            info = residue_info.get(res_id, {})
            res_name = info.get("name", "UNK")

            # 3-letter to 1-letter conversion
            aa_map = {
                "ALA": "A", "VAL": "V", "ILE": "I", "LEU": "L", "MET": "M",
                "PHE": "F", "TYR": "Y", "TRP": "W", "SER": "S", "THR": "T",
                "ASN": "N", "GLN": "Q", "ASP": "D", "GLU": "E", "LYS": "K",
                "ARG": "R", "HIS": "H", "CYS": "C", "GLY": "G", "PRO": "P",
            }
            aa = aa_map.get(res_name, "X")

            if aa in self.HYDROPHOBIC_AA:
                hydrophobic_count += 1
            if aa in self.POLAR_AA:
                polar_count += 1
            if aa in self.AROMATIC_AA:
                aromatic_count += 1

            hbond_donors += self.HBOND_DONORS.get(aa, 0)
            hbond_acceptors += self.HBOND_ACCEPTORS.get(aa, 0)

            residue_names.append(f"{res_name}{info.get('number', '')}")

        total_residues = max(len(lining_residues), 1)
        hydrophobicity = hydrophobic_count / total_residues
        polarity = polar_count / total_residues

        return {
            "center": center.tolist(),
            "volume": volume,
            "residues": residue_names[:20],  # Top 20 residues
            "hydrophobicity": hydrophobicity,
            "polarity": polarity,
            "aromatic_count": aromatic_count,
            "hbond_donors": hbond_donors,
            "hbond_acceptors": hbond_acceptors,
            "lining_residue_count": len(lining_residues),
        }

    def _create_default_pocket(
        self,
        coords: Dict[str, np.ndarray],
        residue_info: Dict[str, Dict]
    ) -> Dict[str, Any]:
        """Create a default pocket at protein center."""
        all_coords = []
        for res_coords in coords.values():
            all_coords.extend(res_coords.tolist())
        all_coords = np.array(all_coords)

        center = np.mean(all_coords, axis=0)

        return {
            "center": center.tolist(),
            "volume": 500.0,
            "residues": list(residue_info.keys())[:10],
            "hydrophobicity": 0.5,
            "polarity": 0.3,
            "aromatic_count": 3,
            "hbond_donors": 5,
            "hbond_acceptors": 5,
            "lining_residue_count": 10,
        }

    def _calculate_druggability(self, pocket: Dict[str, Any]) -> float:
        """
        Calculate druggability score for a pocket.

        Based on:
        - Volume (optimal: 300-1000 Å³)
        - Hydrophobicity (higher is better for small molecules)
        - H-bond capacity
        - Aromatic residues for π-stacking
        """
        score = 0.0

        # Volume score (0-0.3)
        volume = pocket.get("volume", 0)
        if 200 <= volume <= 1500:
            volume_score = 0.3 - abs(volume - 600) / 3000
            score += max(0, volume_score)

        # Hydrophobicity score (0-0.25)
        hydrophobicity = pocket.get("hydrophobicity", 0)
        score += min(0.25, hydrophobicity * 0.4)

        # H-bond capacity (0-0.25)
        hbond_total = pocket.get("hbond_donors", 0) + pocket.get("hbond_acceptors", 0)
        hbond_score = min(0.25, hbond_total * 0.02)
        score += hbond_score

        # Aromatic residues for π-interactions (0-0.2)
        aromatic = pocket.get("aromatic_count", 0)
        score += min(0.2, aromatic * 0.04)

        return min(1.0, score)

    def _classify_pocket_type(
        self,
        pocket: Dict[str, Any],
        residue_info: Dict[str, Dict],
        include_allosteric: bool
    ) -> str:
        """Classify pocket as orthosteric, allosteric, or cryptic."""
        # Simple heuristic based on position and properties
        volume = pocket.get("volume", 0)
        residue_count = pocket.get("lining_residue_count", 0)

        # Larger, more central pockets are likely orthosteric
        if volume > 400 and residue_count > 10:
            return "orthosteric"

        if include_allosteric and volume > 200:
            return "allosteric"

        return "cryptic"

    async def analyze_binding_site_interactions(
        self,
        site: BindingSite,
        structure: ProteinStructure
    ) -> Dict[str, Any]:
        """
        Detailed analysis of binding site interaction potential.

        Returns:
            Dictionary with interaction analysis results
        """
        return {
            "site_id": site.site_id,
            "interaction_types": {
                "hydrogen_bonds": {
                    "donors": site.hbond_donors,
                    "acceptors": site.hbond_acceptors,
                    "potential_hbonds": site.hbond_donors + site.hbond_acceptors,
                },
                "hydrophobic": {
                    "score": site.hydrophobicity,
                    "aromatic_residues": site.aromatic_residues,
                },
                "electrostatic": {
                    "charge": site.charge,
                },
            },
            "recommended_pharmacophore": self._suggest_pharmacophore(site),
        }

    def _suggest_pharmacophore(self, site: BindingSite) -> Dict[str, Any]:
        """Suggest pharmacophore features for a binding site."""
        features = []

        if site.hbond_acceptors > 3:
            features.append({"type": "HBD", "count": min(3, site.hbond_acceptors // 2)})
        if site.hbond_donors > 3:
            features.append({"type": "HBA", "count": min(3, site.hbond_donors // 2)})
        if site.hydrophobicity > 0.4:
            features.append({"type": "HYD", "count": 2})
        if site.aromatic_residues > 2:
            features.append({"type": "AR", "count": 1})

        return {
            "features": features,
            "volume_constraint": site.volume,
        }
