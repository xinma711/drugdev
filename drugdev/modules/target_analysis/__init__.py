"""
Target analysis module for structure prediction and druggability assessment.
"""

from drugdev.modules.target_analysis.analyzer import TargetAnalyzer
from drugdev.modules.target_analysis.alphafold import AlphaFoldClient
from drugdev.modules.target_analysis.binding_site import BindingSitePredictor
from drugdev.modules.target_analysis.druggability import DruggabilityAssessor

__all__ = [
    "TargetAnalyzer",
    "AlphaFoldClient",
    "BindingSitePredictor",
    "DruggabilityAssessor",
]
