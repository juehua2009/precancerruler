---
name: precancer_ruler
description: "Build endpoint-anchored expression trajectory axes for precursor-to-cancer sequences under one frozen construction, with blinded sampling-context labels and a label-permutation null for gene sharing, when placing a new cancer's precursor on a comparable ruler."
---

# PrecancerRuler

## Decide whether a series is admissible

- Admit a cancer only when one public series measures a normal stratum, an advanced precursor stratum and an invasive stratum of the same organ in a single cohort, with every stratum at n of 3 or more and the frozen construction below applicable to its data type.

- Treat the roster this rule produces as a convenience sample of the public record, never as a survey of carcinogenesis, and state that in every report the roster feeds.

- Expect the admission rule to exclude cancers whose precursor phase is brief, rarely sampled as such, or has no recognised precursor at all, and name the structural bias plainly, since the admitted cancers lean toward slowly progressing, well-staged pathways of the kind screening programmes are built around.

- Never repair the bias with a prediction about the excluded cancers, because a concurrently sampled precursor cannot serve as evidence about where excluded cancers would sit (see the sampling context section).

- Lock the roster before building, and build any axis discovered after the lock as a supplement axis reported by shape only, outside every roster, threshold and gene-layer computation in the main analysis.

## Build the axis under one frozen construction

- Pool the cohort's normal or earliest non-neoplastic stratum as the 0-end and its invasive stratum as the 1-end, and use no other stratum in construction, since intermediate strata are placed by projection only.

- Convert each gene's per-sample value to its percentile (PCT) within that sample across the axis's gene space, so the coordinate is built from within-sample relative ranks and never from absolute expression units.

- Take the ruler at band B as the B genes with the largest absolute endpoint-median PCT difference in each direction, giving an up list and a down list of B genes each.

- Score a sample as its mean PCT over the ruler genes minus the 0-end pool's mean, rescaled so the 1-end pool's median coordinate is 1.

- Compute nested bands 10, 20, 50, 100, 200 and 500 for every axis, with each smaller band contained in the next, and read every headline quantity at band 200.

- Project an outside cohort onto an existing axis with that axis's own ruler and its own 0-end and 1-end for rescaling, and re-estimate nothing.

- Refuse an axis whose endpoints fail the pooling rule, for example a 1-end containing metastatic material or an endpoint selected by a preliminary coordinate, and report such an axis as reference geometry only, with no shape class and no gene-layer entry.

## Apply the construction revision identically to every axis

- Restrict every axis's gene space to GENCODE v36 protein-coding genes, 19,938 symbols in the reference build, before any filter or ruler is computed.

- Apply the expression limb by data type, using CPM of 1 or more in at least n samples for count data, where n is that axis's smallest stratum size, and the FPKM of 1 or more analogue for FPKM data with the unit mapping stated in the methods record.

- Mark the expression limb not applicable for microarray and cDNA series, whose gene space is a fixed manufacturer probe set with no detection quantity to threshold, and reduce the construction for those axes to the protein-coding limb with the original probe to symbol collapse unchanged.

- Infer each sample's sex before any exclusion, on the original pre-filter matrix, using the mean signal across the protein-coding chrY marker genes present (drawn from RPS4Y1, KDM5D, USP9Y, DDX3Y, UTY, NLGN4Y, ZFY, EIF1AY, TBL1Y, TMSB4Y and PRKY), calling male when the mean reaches 1 in the sample's native unit, and for array data using mean z-scored chrY intensity minus z-scored XIST with male called above 0.

- Report each axis's endpoint-pool sex composition from those calls before excluding anything, and flag any platform where the inference does not separate the sexes credibly as a method limit of that data type rather than a sample annotation.

- Exclude sex chromosomes after inference, removing all chrY genes and, on chrX, XIST plus the Tukiainen 2017 escape and variable set, so no axis's shape can be a sex-composition artefact of its endpoint pools.

- Rebuild every axis from its deposited text or count artifacts whenever the construction revision changes, reading no intermediate pickle files, and assert each rebuild against the axis's saved coordinates, band sets and stratum medians before any filter is applied.

- Apply one dated construction revision to all axes at once, and never let two axes in one comparison rest on different revisions.

## Read the axis and classify its shape

- Read stratum medians at band 200 and take the advanced precursor, the most advanced non-invasive stratum, as the judged precursor, stating the judged sequence whenever a stratum lies on the path but outside it.

- Classify with the frozen rules in this order, applied unchanged to every axis, calling the axis UNRESOLVED when it shows two or more inversions at band 200 or any inversion below -0.20, otherwise EARLY-LOADING when the advanced precursor median reaches 0.50, otherwise JUMP-AT-INVASION when the largest adjacent-stratum step is the step from the advanced precursor to invasion and the precursor median is below 0.35, and otherwise GRADED.

- Report two derived quantities with every axis, the margin (the precursor median minus 0.50) and the invasion-step share (the fraction of the judged span from the 0-end to the first invasive stratum taken by the precursor to invasion step).

- State every shape label as a description of this series under this construction, never as a property of the cancer, and cite the internal warnings when a reading sits near a boundary, since one precursor measured on two platforms can straddle the 0.50 line and a shape call can be manufactured by ruler choice.

- Pre-state the reading for any contested axis before the deciding computation runs, as a conjunction of checkable conditions at band 200 with the cross-band disagreement outcome named in advance, and apply the pre-stated reading verbatim when the result lands.

## Label sampling context blind, before any cross-tabulation

- Label every precursor stratum's sampling context from the source records alone, using the GEO sample records and the source publication's Methods and abstract, with the labeller never reading, opening or searching any file containing axis coordinates, shape classifications or results.

- Fix and archive each label together with its verbatim supporting evidence and its evidence grade (full text read, or records and abstract only when the full text is paywalled) before any cross-tabulation against shape is performed, and record any later resolution attempt as a dated amendment that leaves the archived label standing unless new verbatim evidence arrives.

- Use three label values, CONCURRENT when the precursor specimens came from organs or patients that also carried invasive cancer in the same sampling context, SOLITARY when they came from patients without invasive cancer sampled on their own indication, and MIXED/INDETERMINATE when the series demonstrably contains both designs or the records do not establish which, choosing indeterminate over guessing.

- Give one label to all platforms of a single cohort, since they share one sampling design.

- Report shape frequencies stratified by the label and treat the indeterminate fraction itself as a finding about the public record, because in the reference collection 7 of 15 labelled units could not be resolved.

- Warn in every write-up that concurrent sampling can manufacture an early-loading reading, because a precursor taken from a cancer-bearing organ may sit far along the axis for reasons unrelated to its own biology, and never use a concurrently sampled axis (the ovarian STIC axis at 0.909 is the standing example) as evidence for a shape frequency claim.

- State what would decide the sampling question when the data cannot, naming the series whose sample-level provenance resolution or paywalled full texts would move axes out of the indeterminate block.

## Count gene sharing against the permutation null

- Record stage lists and an onset-timing matrix for exactly the axes that carry shape labels, so the shape table, the gene layer and the null share one identical scope, no more and no fewer.

- Report recurrence primarily as a spectrum, the number of genes entering at least k axes' band-200 lists at each depth k, counted per axis and collapsed per cancer, because a set defined at a single threshold can flip on one axis.

- Apply the two-thirds core rule only as a secondary summary, at least 10 of 14 axes (or at least 8 of 11 cancers collapsed) in the reference collection, and accompany any core with its leave-one-axis-out stability count.

- Recompute the core once per axis with that axis dropped and the threshold set at 9 of the remaining 13, call a gene stable only when it enters at least 12 of the 14 recomputations, and report any gene below that bar by its recurrence counts rather than as a core member, as CTHRC1 (9 of 14 axes, 5 of 14 recomputations) is reported by count throughout the reference paper.

- Compute the measurement-conditioned core on the fraction of measuring axes for genes measured in at least 10 axes and present in at least two lists, with guard variants at other measuring-axis floors reported alongside, and flag any gene sitting exactly at a threshold edge as one list membership away from crossing it.

- Judge every recurrence count against a label-permutation null as the standing standard, permuting sample stratum labels within each axis with stratum sizes preserved, rebuilding the endpoints, and recomputing the lists by the identical frozen construction, so each dataset's correlation structure, expression distribution and realised list-proneness survive and only the label to expression association breaks.

- Run the permutation null at 500 permutations with a fixed recorded seed, compute empirical p with the (k+1)/(N+1) convention, and report no p below the resolution floor that N sets (0.002 at 500 permutations).

- Gate the null run on exact reproduction, rebuilding every axis under its true labels first and aborting before any permutation when the deposited lists and cores are not reproduced.

- Show the uniform-draw null only as a comparison that motivates the standard, never as evidence, since it ignores list-proneness and underestimates chance recurrence roughly 8 to 20 fold in the reference collection.

- State the null's scope limit wherever its p-values are used, since it prices chance under the construction and prices nothing aligned with the stratum labels, sampling context included.

- Limit the biology of recurrence to one sentence unless the data prove more, because recurrent up genes in the reference collection are dominated by matrix-remodelling and inflammatory programmes consistent with a shared stromal and immune-composition reaction, not an epithelial programme.

- Lead with effect sizes for any per-gene shape contrast and mark its p-values descriptive only, since genes within a set are correlated.

## Hold the standing gates

- Generate every gene list, ruler membership and number in a report by script from the frozen source files, and never write one from memory or plausibility.

- Assert the expected sample, stratum and gene counts in every summary or aggregation script and fail loudly on a mismatch, stating the asserted n with every delivered summary.

- Register readings, thresholds and success rules from metadata and gene counts alone before the corresponding results are seen, and label anything computed after results are seen as exploratory in the record and in the text.

- Edit manuscripts by deletion and sentence merging only, never retyping a number, and run a scripted number diff before release so every number in a new draft traces to the base draft or a named result file.

- Deposit the axes, the per-axis construction records, the labels with their verbatim evidence, the cross-tabulation and both null result files together, so another group can rebuild, extend or dispute every axis.

## Use the reference collection as the worked example

- Treat the fourteen axes across eleven cancers in the split paper project (project folder `~/workspace/lung-trajectory/analysis_paper/split_cross_cancer/`, with the labels archive at `~/workspace/lung-trajectory/SAMPLING_DESIGN_LABELS_2026-12-06.md`) as the reference implementation of this skill, and read its deposited comparison tables before adapting any step.

- Carry the collection's honest characterisation into any reuse, hypothesis-negative and resource-positive, since its durable products are the comparable axes, the recorded sampling labels and the null standard rather than a shared shape or a deep common core.

- Teach the collection's central lesson wherever the method is presented, that in cross-cancer precursor comparisons sampling context is a variable that must be recorded per stratum and reported alongside shape, not a footnote recovered afterwards.

## Available connectors

- Use `muse.connector_search` to find other connectors and `muse.skill_search` to find related skills.

- If nothing here fits, look on the web for a maintained API or MCP server and set it up with [Custom Connectors and MCPs](/opt/muse/skills/custom-connector-setup/SKILL.md), or build a custom connector.

## Alternatives for better results

- Project a new cohort onto an existing deposited axis when the question is where that cohort sits, instead of building a new axis whose endpoints cannot be compared with the collection.

- Build the same cancer on a second platform or in a second series when one exists, because the pair is the cheapest internal check on whether a boundary reading is biology or measurement.
