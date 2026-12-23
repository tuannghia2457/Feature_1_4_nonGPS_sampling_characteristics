"""Scores between query and reference descriptors, shape (n, 2, bins): block 0 geometry, block 1 appearance."""

import numpy as np


def squared_distance(query, reference, weights):
    """D_W^2 of the manuscript, (queries, references)."""
    return sum(w * ((query[:, None, k] - reference[None, :, k]) ** 2).sum(-1) for k, w in enumerate(weights))


def variance_floor(areas, fraction, gray):
    """Model-error variance per bin: a fixed fraction of the largest possible bin value."""
    return np.stack([(fraction * areas) ** 2, (fraction * gray * areas) ** 2])


def gaussian_score(query, reference, query_var, reference_var, floor, weights):
    """Weighted -2 log likelihood of the difference, independent Gaussian bins, constants dropped.

    Unlike D_W this is a score, not a metric: it can be negative and is not zero for equal means.
    """
    total = 0
    for k, w in enumerate(weights):
        var = query_var[:, None, k] + reference_var[None, :, k] + floor[k]
        total = total + w * ((query[:, None, k] - reference[None, :, k]) ** 2 / var + np.log(var)).sum(-1)
    return total


def posterior_mass(scores, positions, chosen, radius, temperature=1.0):
    """Softmax weight of all hypotheses placed within `radius` of the chosen one. Not a calibrated probability."""
    logits = -np.asarray(scores) / (2 * temperature)
    weight = np.exp(logits - logits.max())
    near = np.linalg.norm(positions - positions[chosen], axis=1) <= radius
    return float(weight[near].sum() / weight.sum())
