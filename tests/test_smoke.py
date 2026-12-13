# SPDX-License-Identifier: Apache-2.0
from genrelpriv.experiment import run


def test_release_without_noise_leaks_and_noise_reduces_it():
    res = run(cohort=60, outsiders=60, reference=60, seq_length=1e6,
              epsilons=[1], seed=3)
    rows = {r["epsilon"]: r for r in res["rows"]}
    assert rows["none"]["attack_auc"] > 0.7
    assert rows["1"]["attack_auc"] < rows["none"]["attack_auc"]
