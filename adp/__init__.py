"""
Automated Dose Prediction (ADP) Library

A Python library for preclinical human dose projection based on pharmacokinetic data
and compound properties. Supports one-compartment and two-compartment PK models with
allometric scaling from animal to human.
"""

from .DosePredictor import DosePredictor

__version__ = "1.0.0"

__all__ = [
    'DosePredictor'
]

