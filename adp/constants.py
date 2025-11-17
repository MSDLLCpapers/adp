"""
Constants for allometric scaling and dose prediction calculations.

This module defines body weights and single-species allometry (SSA) factors
for different species used in preclinical to human dose projections.
"""

from typing import Tuple

import numpy as np

RAT_SSA = 0.152
DOG_SSA = 0.410
MONKEY_SSA = 0.407

HUMAN_BW = 70
RAT_BW = 0.25
DOG_BW = 12
MONKEY_BW = 8
MOUSE_BW = 0.025

unit_dose = 1


def get_default_body_weight_and_ssa(organism: str) -> Tuple[float, float]:
    """Get default body weight and single-species allometry factor for an organism.
    
    Args:
        organism: Name of the organism (case-insensitive). Supported values:
                 'RAT', 'DOG', 'MONKEY', 'MOUSE', 'HUMAN'
    
    Returns:
        Tuple of (body_weight_kg, ssa_factor). For species without SSA (MOUSE, HUMAN),
        returns np.nan as the SSA factor.
    
    Raises:
        Exception: If organism is not recognized
    """
    organism_upper = organism.upper()
    
    if "RAT" in organism_upper:
        return RAT_BW, RAT_SSA
    elif "DOG" in organism_upper:
        return DOG_BW, DOG_SSA
    elif "MONKEY" in organism_upper:
        return MONKEY_BW, MONKEY_SSA
    elif "MOUSE" in organism_upper:
        return MOUSE_BW, np.nan
    elif "HUMAN" in organism_upper:
        return HUMAN_BW, np.nan
    else:
        raise Exception(f'Default body weight and SSA not found for organism={organism}')

