# PrecancerRuler

**An endpoint-anchored ruler for precursor-to-cancer expression trajectories, built under one frozen construction so that different cancers can be placed on comparable coordinates.**

PrecancerRuler takes one transcriptomic series that measures a normal stratum, one or more precursor strata, and an invasive stratum of the same organ, and builds a trajectory axis for that cancer:

- the **0-end** is the pooled normal (or earliest non-neoplastic) stratum and the **1-end** is the pooled invasive stratum — no other stratum is used in construction;
- each sample is scored by **within-sample relative ranks** (per-sample percentiles, PCT), never by absolute expression units, so the coordinate is unit-free;
- the **ruler** at band *B* is the *B* genes with the largest endpoint difference in mean PCT in each direction (an up list and a down list), computed at the nested bands 10 ⊂ 20 ⊂ 50 ⊂ 100 ⊂ 200 ⊂ 500, with **band 200 the primary read**;
- a sample's coordinate is its mean-PCT contrast over the ruler genes, rescaled so the 0-end pool sits at 0 and the 1-end pool's median is 1;
- the axis's **shape** is read by a frozen classifier (EARLY-LOADING / JUMP-AT-INVASION / GRADED / UNRESOLVED) from the stratum medians at band 200, reported with the precursor **margin** and the **invasion-step share**;
- each precursor stratum's **sampling context** (CONCURRENT / SOLITARY / MIXED-INDETERMINATE) is labelled blind, from the source records alone, before any cross-tabulation — because a precursor sampled from a cancer-bearing organ can sit far along the axis for reasons unrelated to its own biology;
- **gene sharing** across axes is counted as a recurrence spectrum and judged against a **label-permutation null** (500 permutations, stratum sizes preserved, endpoints rebuilt by the identical construction), which is the standing standard; a uniform-draw null is shown only as a comparison.

A dated construction revision is applied identically to every axis: the gene space is restricted to GENCODE v36 protein-coding genes, an expression filter is applied by data type (CPM ≥ 1 — or the FPKM analogue — in at least as many samples as the smallest stratum; not applicable to fixed-probe array data), sample sex is inferred from chrY marker signal, and sex chromosomes are then excluded (all chrY genes; on chrX, XIST plus the Tukiainen et al. 2017 escape/variable set), so no axis's shape can be a sex-composition artefact of its endpoint pools.

## The reference collection

The worked example and reference implementation is the cross-cancer precursor-trajectory collection: **fourteen axes across eleven cancers** (lung squamous, colorectal ×2, pancreatic ×2, gastric, oesophageal, breast, prostate, cervical, oral, skin, gallbladder, plus supplement axes), every axis built under the construction above. Its honest characterisation is **hypothesis-negative, resource-positive**: the durable products are the comparable axes, the recorded sampling-context labels, and the permutation-null standard — not a shared shape or a deep common core. The collection's central lesson, carried wherever the method is presented, is that **in cross-cancer precursor comparisons, sampling context is a variable that must be recorded per stratum and reported alongside shape**.

## Repository layout

```
SKILL.md                    the method as an agent skill (public single-file format)
INSTRUCTIONS.md             companion instructions for using the skill with an agent
skill.yaml                  skill metadata (local-format companion)
README.md                   this file
R/
  precancer_ruler.R         reference implementation (R, base/stats only)
  precancer_ruler_null.R    gene-sharing label-permutation null (R)
python/
  precancer_ruler.py        reference implementation (Python, numpy/pandas/scipy)
  precancer_ruler_null.py   gene-sharing label-permutation null (Python)
examples/
  WORKED_EXAMPLE.md         how the reference collection serves as the worked example
tests/
  verify_implementations.py cross-language verification against the deposited
                            gastric axis (fixture in tests/fixture/)
  verification_log.txt      output of the verification run shipped with this release
```

## Install the skill

1. Copy this folder (or at least `SKILL.md`) into your agent's custom-skills directory as the `precancer_ruler` skill.
2. Start a new session so the skill loads.
3. Verify the load: ask your agent to summarise the skill's admission rule — one public series holding a normal stratum, an advanced precursor stratum, and an invasive stratum of the same organ in a single cohort, every stratum at n ≥ 3.

See `INSTRUCTIONS.md` for the full companion instructions, including the copy-paste prompt template for starting a run.

## Run the implementations

Both implementations expose the same three operations — `build_ruler` (endpoint pools → per-band up/down gene lists and anchors), `project_samples` (expression matrix + ruler → per-sample coordinates at all six bands), and `classify_shape` (stratum medians at band 200 → shape label, margin, invasion-step share) — plus the construction-revision preprocessing (gene-universe filter, expression filter, sex inference, sex-chromosome exclusion) as separable functions. The reference gene sets (GENCODE v36 protein-coding symbols; the chrY set; the Tukiainen escape/variable set) are function inputs, never hard-coded.

Python:

```python
import pandas as pd
from precancer_ruler import build_ruler, project_samples, classify_shape

X = pd.read_csv("expression.tsv", sep="\t", index_col=0)   # genes x samples
ruler = build_ruler(X[normal_samples], X[invasive_samples])
coords = project_samples(X, ruler)                          # coord_10 ... coord_500
medians = coords.groupby(strata)["coord_200"].median()
reading = classify_shape(medians, sequence)
```

R:

```r
source("R/precancer_ruler.R")
X <- as.matrix(read.delim("expression.tsv", row.names = 1))  # genes x samples
ruler <- build_ruler(X[, normal_samples], X[, invasive_samples])
coords <- project_samples(X, ruler)
medians <- tapply(coords[, "coord_200"], strata, median)
reading <- classify_shape(medians, sequence)
```

## Verification

`tests/verify_implementations.py` rebuilds the deposited gastric axis (GSE191275) from its source artifact using the project's own loader, runs both reference implementations on it, and compares them against each other and against the deposited per-sample coordinates, ruler lists, and shape classification. The shipped `tests/verification_log.txt` records exactly what was verified — axis, sample count, and maximum discrepancies. The two implementations are required to agree to floating-point precision before any release.

## Licence

Code (R/, python/, tests/): MIT Licence — see LICENSE.
Text (SKILL.md, INSTRUCTIONS.md, README.md, examples/): CC BY 4.0 — see LICENSE-TEXT.

## Citation

> **Placeholder.** PrecancerRuler, version 0.1.0. Zenodo DOI: *to be added when the first release is deposited.* Please also cite the cross-cancer precursor-trajectory resource paper (the reference collection) when you use the method.
