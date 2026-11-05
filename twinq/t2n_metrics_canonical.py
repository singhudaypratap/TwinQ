#!/usr/bin/env python3
"""Canonical scientific metrics for the T2n study."""
from __future__ import annotations
import numpy as np

def mean_cij_from_pairs(pair_values):
    x = np.asarray(pair_values, dtype=float)
    if x.shape[-1] != 6:
        raise ValueError(f"Expected six i<j pair values for N=4, got {x.shape}")
    return np.mean(x, axis=-1)

def trajectory_rmse(values, reference):
    values = np.asarray(values, dtype=float)
    reference = np.asarray(reference, dtype=float)
    if values.shape != reference.shape:
        raise ValueError(f"Shape mismatch: {values.shape} vs {reference.shape}")
    return float(np.sqrt(np.mean((values - reference) ** 2)))

def cij_rmse_from_pairs(hw_pairs, ref_pairs):
    return trajectory_rmse(
        mean_cij_from_pairs(hw_pairs),
        mean_cij_from_pairs(ref_pairs),
    )

def cij_rmse_from_cij_trajectories(hw_cij, ref_cij):
    return trajectory_rmse(hw_cij, ref_cij)

def relative_change(reference_error, new_error):
    if reference_error == 0:
        raise ZeroDivisionError("Reference error is zero.")
    return 100.0 * (reference_error - new_error) / reference_error
