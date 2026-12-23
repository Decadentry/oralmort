"""oralmort: oral-health practices and mortality with inverse probability weighting and bias analysis.

Research and education use only. Not a medical device.
"""

from .evalue import bias_adjusted, bounding_factor, evalue_estimate, hr_to_rr
from .ipw import balance_table, propensity_scores, stabilized_weights
from .power import interaction_power

__all__ = [
    "evalue_estimate",
    "hr_to_rr",
    "bounding_factor",
    "bias_adjusted",
    "propensity_scores",
    "stabilized_weights",
    "balance_table",
    "interaction_power",
]
__version__ = "1.0.0"
