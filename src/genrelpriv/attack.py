# SPDX-License-Identifier: Apache-2.0
"""Membership inference against released allele frequencies.

Likelihood-ratio statistic in the style of Sankararaman et al. (2009):
compares how well a target genome fits the released pool versus a public
reference panel.
"""
import numpy as np

EPS = 1e-3


def lr_score(target: np.ndarray, pool_freq: np.ndarray,
             ref_freq: np.ndarray) -> float:
    p = np.clip(pool_freq, EPS, 1 - EPS)
    q = np.clip(ref_freq, EPS, 1 - EPS)
    x = target / 2.0
    return float(np.sum(x * np.log(p / q) + (1 - x) * np.log((1 - p) / (1 - q))))


def auc(member_scores, nonmember_scores) -> float:
    """Probability a random member scores above a random non-member."""
    a = np.asarray(member_scores)[:, None]
    b = np.asarray(nonmember_scores)[None, :]
    return float((a > b).mean() + 0.5 * (a == b).mean())
