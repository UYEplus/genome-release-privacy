# SPDX-License-Identifier: Apache-2.0
"""Release allele frequencies, with or without differential privacy."""
import numpy as np


def allele_frequencies(geno: np.ndarray) -> np.ndarray:
    return geno.mean(axis=0) / 2.0


def dp_allele_frequencies(geno: np.ndarray, epsilon: float,
                          rng: np.random.Generator) -> np.ndarray:
    """Laplace mechanism on all sites at once.

    Changing one person changes each site's frequency by at most 1/n, so the
    L1 sensitivity of the whole vector is m/n (m sites). Epsilon is the
    per-person budget for this one release.
    """
    n, m = geno.shape
    scale = (m / n) / epsilon
    noisy = allele_frequencies(geno) + rng.laplace(0.0, scale, size=m)
    return np.clip(noisy, 0.0, 1.0)
