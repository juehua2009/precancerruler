# PrecancerRuler — Instructions

## 1. What this is

This is an executable method, packaged as an agent skill, for building a frozen-ruler trajectory axis for one cancer: from one public transcriptomic series, it places that cancer's precursor strata on a coordinate that runs from normal tissue (0) to invasive cancer (1), under a construction that is identical for every cancer it is applied to. It comes from the cross-cancer precursor-trajectory resource paper, whose reference collection — fourteen axes across eleven cancers, built under this same construction — is the worked example. The collection's honest characterisation is hypothesis-negative and resource-positive: its durable products are the comparable axes, the recorded sampling-context labels, and the permutation-null standard, not a shared shape or a deep common core.

## 2. What you need before starting

Have these ready. Everything else — the construction, the band set, the classifier, the null — is frozen inside the skill and is not an input.

- **A candidate public series that meets the admission rule.** One series, one cohort, one organ, measuring a normal stratum, an advanced precursor stratum, and an invasive stratum, with every stratum at n of 3 or more, and data of a type the frozen construction applies to. If your series does not meet this rule, stop here — see §7.
- **The stratum-to-sample mapping.** Which samples in the series belong to which stratum (normal, each precursor stratum, invasive), from the series' own records.
- **A decision on the endpoint.** The 1-end is the series' invasive stratum, pooled; the 0-end is its normal (or earliest non-neoplastic) stratum, pooled. No other stratum is used in construction — intermediate strata are placed by projection only.
- **An agent environment that loads skills** (e.g. Muse), with file and code execution and web access to the public repositories (GEO, ArrayExpress) so the agent can fetch the series and its sample records.

## 3. Install

1. Unzip the skill package and place the `precancer_ruler` folder in your agent's custom-skills directory.
2. Start a new session so the skill loads.
3. Verify the load: ask your agent to summarise the skill's admission rule back to you. It should state the rule from §2 above — one series holding normal, advanced precursor, and invasive strata of the same organ in a single cohort, every stratum at n of 3 or more. If it cannot, the skill is not loaded; fix the placement before going further.

## 4. Start a run

Paste this prompt to your agent, filling in the blanks:

```
Use the precancer_ruler skill, end to end, for this cancer:

- Cancer / organ: [e.g. gastric]
- Series accession: [e.g. GSE_______]
- Stratum mapping: normal = [sample group], precursor strata = [sample groups,
  in order], invasive = [sample group]
- Endpoint: the invasive stratum above is the 1-end; the normal stratum is the 0-end.

Follow the skill exactly. Check admission first and stop at the admission gate
if the series does not qualify — do not relax the rule. Pre-register the
readings, thresholds and success rules before you compute any coordinates, and
label anything computed after results are seen as exploratory. Report back to
me at the admission gate, at any endpoint ambiguity, and at any gap in the
sampling-context evidence.
```

Expect the agent to move through these stages in order:

1. **Admission check** — the series is tested against the admission rule before anything is built.
2. **Frozen construction** — endpoints pooled, the construction revision applied, the axis built, per-sample coordinates computed at every band.
3. **Axis and shape reading** — stratum medians at band 200, the shape classification, the margin, and the invasion-step share.
4. **Blinded sampling-context labelling** — each precursor stratum labelled from the source records alone, by a labeller who has not seen the coordinates or the shape, with the labels and their verbatim evidence archived before any cross-tabulation.
5. **Gene layer** — only if your axis is joining the cross-cancer collection: recurrence counted against the label-permutation null, with leave-one-axis-out stability.
6. **Deposit-ready outputs** — the axis, its construction record, the labels with their evidence, and the null results, assembled together.

The agent should come back to you at three points: **admission failure** (the series does not qualify — your call whether to choose a different series), **endpoint ambiguity** (the records do not make the invasive or normal stratum unambiguous), and **sampling-context evidence gaps** (the records do not establish how the precursor specimens were sampled).

## 5. What you get

- Per-sample coordinates at all bands (10, 20, 50, 100, 200, 500), with band 200 as the headline reading.
- Stratum medians at band 200.
- The shape classification (EARLY-LOADING, JUMP-AT-INVASION, GRADED, or UNRESOLVED), reported with the margin (precursor median minus 0.50) and the invasion-step share — and stated as a description of this series under this construction, never as a property of the cancer.
- Sampling-context labels (CONCURRENT, SOLITARY, or MIXED/INDETERMINATE) with the archived verbatim evidence and its evidence grade for each label.
- If the axis joins the collection: gene-sharing recurrence counts against the label-permutation null, with leave-one-axis-out stability counts for any core.
- A run record that states the asserted n — samples, strata, genes — at every step, so every number in the outputs traces to a script run against the frozen sources.

## 6. What not to override

These items are frozen. Comparability across cancers is the entire point of the method; an axis built with any of them changed cannot be compared with the collection.

- **The construction revision** — the GENCODE v36 protein-coding gene space, the expression filter by data type, sex inferred from the pre-filter matrix and sex chromosomes excluded afterwards, applied identically to every axis. Two axes in one comparison never rest on different revisions.
- **The band set, with 200 primary** — nested bands 10, 20, 50, 100, 200, 500, each contained in the next; every headline quantity read at band 200.
- **The classifier thresholds** — UNRESOLVED at two or more inversions at band 200 or any inversion below −0.20; EARLY-LOADING at a precursor median of 0.50; JUMP-AT-INVASION only when the largest step is the step into invasion and the precursor median is below 0.35. A shape call can be manufactured by changing these; that is why they do not change.
- **The permutation-null standard** — stratum labels permuted within each axis, endpoints rebuilt, lists recomputed by the identical construction, 500 permutations with a fixed recorded seed. The uniform-draw null underestimates chance recurrence roughly 8- to 20-fold and is shown only as a comparison, never as evidence.
- **The counts-only fallback** — a gene below the leave-one-axis-out stability bar (in the reference collection, entering fewer than 12 of 14 recomputations) is reported by its recurrence counts, never called a core member.
- **The blinded labelling order** — labels and verbatim evidence are fixed and archived before any cross-tabulation against shape. Labelling after seeing the results would let the results choose the labels.

What you may legitimately adapt: your choice of series, the endpoint stratum within the rule above, and platform-specific loading code for getting a series' deposited data into the construction.

## 7. If something fails

- **The series fails admission.** Stop. Do not relax the rule, merge series, or lower the stratum minimum to make it fit. Choose a different series, or record the cancer as not admissible under the rule — the exclusion itself, and the structural bias it creates toward slowly progressing, well-staged pathways, is part of the record.
- **The sampling context cannot be determined.** Label the stratum MIXED/INDETERMINATE and archive what the records do and do not establish. Never guess: in the reference collection 7 of 15 labelled units could not be resolved, and that fraction is itself a finding about the public record.
- **A gene falls below the leave-one-axis-out stability bar.** Report it by its recurrence counts, as CTHRC1 (9 of 14 axes, 5 of 14 recomputations) is reported by count throughout the reference paper. Never promote it to a core member.

## 8. Version and citation

- Skill: Cross-Cancer Precursor Trajectory Ruler, version [VERSION — to be set at first release].
- Reference collection: fourteen axes across eleven cancers; characterisation hypothesis-negative, resource-positive. Its central lesson, which any reuse should carry: in cross-cancer precursor comparisons, sampling context is a variable that must be recorded per stratum and reported alongside shape, not a footnote recovered afterwards.
- Releases of this skill are versioned. Cite the version you used, via its Zenodo DOI: [ZENODO DOI — to be added when the first release is deposited]. If you publish axes built with this skill, deposit the axes, the per-axis construction records, the labels with their verbatim evidence, the cross-tabulation, and both null result files together, so another group can rebuild, extend, or dispute every axis.
