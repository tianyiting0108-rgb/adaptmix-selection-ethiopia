# Pre/post-admixture selection detection in Ethiopian populations (AdaptMix)

Analysis, visualisation and validation scripts from my MSc dissertation
(University College London, 2024), which applied the **AdaptMix** framework
(Mendoza-Revilla et al. 2022) to detect pre- vs post-admixture selection in
Ethiopian populations.

## What was done

AdaptMix estimates allele-frequency drift in an admixed target population and
scores SNPs for selection. In this project I:

- ran AdaptMix across a **parameter sweep** — different surrogate populations
  (Buganda, Palestinian, Sandawe, Yoruba), fine-grained **MAF-binned drift**
  settings, and minimum allele-frequency-shift thresholds;
- **visualised** how the resulting `-log10` p-values changed across settings,
  to assess the stability of selection signals;
- **validated** candidate signals with an independent **FST-style statistic**
  computed from AdaptMix's expected vs. observed allele frequencies.

## Scope (honest)

This is an **application, evaluation and validation** of an existing method,
not a re-implementation of AdaptMix. The AdaptMix software itself is
Mendoza-Revilla et al. (2022) and is not included in this repository.

## Files

- `analysis.R` — cleaned, representative analysis script: data loading,
  significance filtering, the `FST_cal` validation function, and p-value
  comparison plots.

## Data

The raw AdaptMix output files were generated on a university HPC and are not
included here; `analysis.R` is provided as a record of the analysis rather
than a self-contained, re-runnable pipeline.

## Reference

Mendoza-Revilla J, et al. (2022). *AdaptMix* — an admixture-proportion-based
framework for detecting and classifying selection in admixed populations.
