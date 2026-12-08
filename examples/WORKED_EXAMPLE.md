# Worked example — the reference collection

The reference collection of the cross-cancer precursor-trajectory resource
paper is the worked example for PrecancerRuler: fourteen axes across eleven
cancers, each built from one public series under the identical frozen
construction (see `SKILL.md` §"Use the reference collection as the worked
example"). Its deposited outputs — per-sample coordinates at all six bands,
per-axis ruler lists, stratum medians, sampling-context labels with their
verbatim evidence, and both null result files — are the first thing to read
before adapting any step of the method.

Where the collection lives in the source project:

- Project folder: `lung-trajectory/analysis_paper/split_cross_cancer/`
  (drafts, the consolidated stratum-median table
  `axis_stratum_medians_all_bands_2026-12-06.tsv`, and the figure-data
  package).
- Clean-rebuild record (the dated construction revision applied to every
  axis, with per-axis before/after medians, list turnover, and
  endpoint-pool sex compositions):
  `lung-trajectory/CLEAN_REBUILD_ALL_AXES_2026-12-06.md`, with per-axis
  `*_clean_coordinates.tsv`, `*_clean_ruler.json`, `*_clean_delta.tsv`
  and `*_clean_results.json` alongside the build scripts in
  `lung-trajectory/other_adenocarcinomas/clean_rebuild_2026-12-06/`.
- Sampling-context labels archive:
  `lung-trajectory/SAMPLING_DESIGN_LABELS_2026-12-06.md` (7 of the 15
  labelled units could not be resolved — the indeterminate fraction is
  itself a finding about the public record).
- Gene layer and permutation null: `lung-trajectory/gene_layer_14axes_2026-12-06/`
  and `lineage_core_permutation_null_results.json` in the project folder
  (500 permutations, seed 20261206; observed lists reproduced exactly
  before a single permutation was drawn).

## The verification fixture

The fixture used by this release's verification (`tests/fixture/`) is the
collection's gastric axis, GSE191275 (FPKM bulk RNA-seq; gastritis →
intestinal metaplasia → gastric cancer, 10 samples per stratum, 30 samples
total; clean gene space 11,941 genes). It was rebuilt from the deposited
FPKM artifact by the project's own loader (the gastric branch of the
permutation-null script, which replicates the deposited clean-rebuild
driver), and the release implementations are checked against the deposited
`gastric_GSE191275_clean_coordinates.tsv`, `gastric_GSE191275_clean_ruler.json`
and `gastric_GSE191275_clean_results.json`. Under the frozen classifier the
axis reads **JUMP-AT-INVASION** (advanced-precursor median 0.166 at band
200; the largest step is intestinal metaplasia → gastric cancer) — the
pre-stated reading recorded for this axis in the clean-rebuild memo.

The gastric axis is a good first fixture for three reasons: its expression
limb is exercised (FPKM ≥ 1 in ≥ 10 samples), its band-200 ruler lists were
rebuilt almost from scratch by the construction revision (up-list Jaccard
0.031 against the pre-revision lists) while its shape survived, and its
endpoint-pool sex composition was unrecorded in the source metadata and
had to be inferred (gastritis 3M/7F; gastric cancer 6M/4F).
