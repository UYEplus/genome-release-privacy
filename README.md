<!-- SPDX-License-Identifier: Apache-2.0 -->
# genome-release-privacy

Early prototype (v0.1, December 2026) from Oyudo Now LLC, Ulaanbaatar, for the Mongolia Genome Atlas feasibility work.

**Question:** when a small population genomics project publishes allele-frequency summaries, how much do they reveal about whether one person is in the cohort, and what privacy budget keeps that risk low without making the summaries useless?

The code uses **simulated genotypes only** (msprime coalescent simulation). It contains no real person's DNA.

## What it does

1. Simulates one population and splits it into a cohort, non-members and a public reference panel.
2. Releases the cohort's allele frequencies, either exactly or with the Laplace mechanism at several values of epsilon.
3. Runs a likelihood-ratio membership-inference attack (in the style of Sankararaman et al., 2009) and reports the attack AUC (0.5 = reveals nothing) and the mean error of the released frequencies.

## Run it

```
pip install -e .
python -m genrelpriv.experiment
```

Options: `--cohort`, `--outsiders`, `--reference`, `--seq-length`, `--epsilons`, `--seed`.

Test: `pip install -e .[test] && pytest`

## First result (default settings, seed 1)

| Release | Attack AUC | Mean frequency error |
|---|---|---|
| Exact frequencies | 0.73 | 0 |
| Laplace, epsilon 100 | 0.55 | 0.17 |
| Laplace, epsilon 10 | 0.52 | 0.44 |
| Laplace, epsilon 1 | 0.49 | 0.48 |

Exact release lets the attack pick out cohort members well above chance. The simple whole-vector Laplace mechanism removes that, but at a cost that makes the frequencies useless for research. Finding a release method that keeps the attack near 0.5 with useful frequencies, for cohorts of a few hundred to a few thousand people, is the open question this project studies.

## Limits

Single simulated population, simple demography, one attack, one release mechanism. Not a privacy guarantee for any real dataset.

## Licence

Apache-2.0. See LICENSE.
