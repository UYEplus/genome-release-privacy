# SPDX-License-Identifier: Apache-2.0
"""Simulate diploid genotypes with msprime. No real person's data is used."""
import msprime
import numpy as np


def simulate_genotypes(n_individuals: int, seq_length: float = 5e6,
                       ne: float = 10_000, seed: int = 1) -> np.ndarray:
    """Return an (individuals x sites) matrix of 0/1/2 alt-allele counts."""
    ts = msprime.sim_ancestry(samples=n_individuals, population_size=ne,
                              sequence_length=seq_length,
                              recombination_rate=1e-8, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=1e-8, random_seed=seed)
    hap = ts.genotype_matrix().T  # (2n haplotypes x sites)
    hap = np.clip(hap, 0, 1)
    geno = hap[0::2] + hap[1::2]
    return geno.astype(np.int8)
