# SPDX-License-Identifier: Apache-2.0
"""One command: python -m genrelpriv.experiment

Simulates a cohort, a set of non-members and a reference panel from one
population, releases allele frequencies at several privacy budgets, and
reports how well the attack separates members from non-members (AUC).
AUC 0.5 means the release reveals nothing about membership.
"""
import argparse
import json

import numpy as np

from .attack import auc, lr_score
from .release import allele_frequencies, dp_allele_frequencies
from .simulate import simulate_genotypes


def run(cohort: int, outsiders: int, reference: int, seq_length: float,
        epsilons, seed: int) -> dict:
    total = cohort + outsiders + reference
    geno = simulate_genotypes(total, seq_length=seq_length, seed=seed)
    geno = geno[:, geno.sum(axis=0) > 0]
    members = geno[:cohort]
    nonmembers = geno[cohort:cohort + outsiders]
    ref_freq = allele_frequencies(geno[cohort + outsiders:])
    rng = np.random.default_rng(seed)

    results = {"sites": int(geno.shape[1]), "cohort": cohort, "rows": []}
    settings = [("none", None)] + [(str(e), e) for e in epsilons]
    for label, eps in settings:
        if eps is None:
            pool = allele_frequencies(members)
        else:
            pool = dp_allele_frequencies(members, eps, rng)
        m = [lr_score(g, pool, ref_freq) for g in members]
        o = [lr_score(g, pool, ref_freq) for g in nonmembers]
        err = float(np.abs(pool - allele_frequencies(members)).mean())
        results["rows"].append({"epsilon": label, "attack_auc": round(auc(m, o), 3),
                                "mean_freq_error": round(err, 4)})
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort", type=int, default=200)
    ap.add_argument("--outsiders", type=int, default=200)
    ap.add_argument("--reference", type=int, default=200)
    ap.add_argument("--seq-length", type=float, default=2e6)
    ap.add_argument("--epsilons", type=float, nargs="+", default=[100, 10, 1])
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    res = run(a.cohort, a.outsiders, a.reference, a.seq_length, a.epsilons, a.seed)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
