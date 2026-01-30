"""
DrugDev - AI-Powered Drug Development Pipeline
==============================================

A comprehensive platform for end-to-end drug discovery and development,
integrating advanced AI agents for target analysis, molecule discovery,
ADMET prediction, PCC selection, and IND preparation.

Author: DrugDev AI Team
Version: 1.0.0
"""

__version__ = "1.0.0"
__author__ = "DrugDev AI Team"

from drugdev.config import DrugDevConfig
from drugdev.agents.coordinator import DrugDevCoordinator
from drugdev.models.project import DrugProject
from drugdev.models.target import Target
from drugdev.models.molecule import Molecule

__all__ = [
    "DrugDevConfig",
    "DrugDevCoordinator",
    "DrugProject",
    "Target",
    "Molecule",
]
