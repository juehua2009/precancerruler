#!/usr/bin/env python
"""PrecancerRuler -- reference implementation of the frozen trajectory-axis
construction ("ruler") used by the lung-trajectory / precancer programme.

PROVENANCE (frozen construction -- do not change the mathematics here
without changing the defining memo):

  * The core estimator (PCT, endpoint delta, banded top/bottom-N ruler,
    raw score, median-anchored coordinate) reproduces, definition for
    definition,
        lung-trajectory/other_adenocarcinomas/scripts/build_axis.py
    (the original build; its own header notes the construction was
    inherited frozen from lung axis_v1/scripts/05_squamous_axis.py), as
    factored in
        lung-trajectory/other_adenocarcinomas/clean_rebuild_2026-12-06/
            common_clean.py   (pct_matrix, build_axis, classify,
                               apply_filters)

  * The shape classifier (``classify_shape``) is the verbatim logic of
    ``common_clean.classify`` / ``build_axis.build`` at band 200.

  * The preprocessing helpers mirror
        common_clean.apply_filters          -> apply_construction_revision
        refs.infer_sex_counts               -> infer_sex_counts_fpkm
        refs.infer_sex_array                -> infer_sex_array
    from
        lung-trajectory/other_adenocarcinomas/clean_rebuild_2026-12-06/
            refs.py

ESTIMATOR DEFINITIONS (exactly as in the originals):

  * Matrices are genes x samples (pandas DataFrame, index = gene
    symbols, columns = sample ids), float64.
  * PCT: for each sample column j,
        pct[:, j] = scipy.stats.rankdata(X[:, j]) / n_genes
    (average ranks for ties, ranks 1..G).
  * Endpoint delta per gene = mean PCT over the 1-end pool samples
    minus mean PCT over the 0-end pool samples.  (Means, not medians.)
  * Ruler at band B: up list = the B genes with the largest delta
    (pandas sort, descending); down list = the B genes with the
    smallest delta (pandas sort, ascending).  Bands are
    [10, 20, 50, 100, 200, 500]; the lists are nested by construction.
  * Raw score at band n for a sample = mean PCT over the up_n genes
    minus mean PCT over the down_n genes.
  * Coordinate at band n = (raw - a0_n) / (a1_n - a0_n), where a0_n is
    the MEDIAN of raw over the 0-end pool and a1_n the MEDIAN of raw
    over the 1-end pool.
  * Stratum median = median of the coordinates within the stratum.

REFERENCE GENE SETS are INPUTS to the preprocessing functions, never
hard-coded lists in this module.  The reference build
(clean_rebuild_2026-12-06/refs.py) obtains them as follows:

  * Protein-coding symbols: gene_name values of GENCODE v36
    (comprehensive annotation, GRCh38) GTF entries whose gene_type is
    "protein_coding" (``refs.load_gencode``).
  * chrY set: protein-coding symbols whose GENCODE v36 protein-coding
    entry lies on chrY (``refs.sex_chr_sets``).
  * chrX escape set: protein-coding symbols on chrX whose gene appears
    in Tukiainen et al., Nature 2017, Supplementary Table 1 with
    Combined XCI status in {"escape", "variable"}
    (``refs.load_escapees`` + ``refs.sex_chr_sets``).

The one hard-coded gene list in this module is Y_MARKERS, the chrY
marker panel of refs.py used only for sex inference (it is part of the
frozen method, not a reference gene set); XIST is likewise named by the
frozen construction itself (refs.py / common_clean.apply_filters).

Dependencies: numpy, pandas, scipy only.  No file paths are read or
written by this module.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.stats import rankdata

__all__ = [
    "BANDS",
    "REPORT_BANDS",
    "Y_MARKERS",
    "Ruler",
    "pct_matrix",
    "build_ruler",
    "project_samples",
    "stratum_medians",
    "classify_shape",
    "expression_filter_counts",
    "expression_filter_fpkm",
    "infer_sex_counts_fpkm",
    "infer_sex_array",
    "apply_construction_revision",
]

#: Ruler bands of the frozen construction (build_axis.BANDS /
#: common_clean.BANDS).
BANDS: Tuple[int, ...] = (10, 20, 50, 100, 200, 500)

#: Bands for which the original reports per-band classifier detail
#: (common_clean.REPORT_BANDS).
REPORT_BANDS: Tuple[int, ...] = (100, 200, 500)

#: chrY marker genes for sex inference, in the order of refs.Y_MARKERS
#: (refs.py).  The per-matrix marker set actually used is the subset
#: present in that matrix's gene index.
Y_MARKERS: List[str] = [
    "DDX3Y", "EIF1AY", "KDM5D", "NLGN4Y", "PRKY", "RPS4Y1",
    "TBL1Y", "TMSB4Y", "USP9Y", "UTY", "ZFY",
]


# ----------------------------------------------------------------------
# Core estimator
# ----------------------------------------------------------------------

def pct_matrix(X: np.ndarray) -> np.ndarray:
    """Per-sample percentile (PCT) matrix.

    Verbatim from build_axis.pct_matrix / common_clean.pct_matrix:
    for each column j, ``rankdata(X[:, j]) / n_genes`` where n_genes is
    the number of rows.  ``X`` is a genes x samples float array;
    returns a float64 array of the same shape.
    """
    X = np.asarray(X)
    out = np.empty_like(X, dtype=np.float64)
    for j in range(X.shape[1]):
        out[:, j] = rankdata(X[:, j]) / X.shape[0]
    return out


@dataclass
class Ruler:
    """A built PrecancerRuler.

    Fields
    ------
    gene_space : list of gene symbols, in the input index order; all
        PCT / delta / projection arithmetic is done on this row order.
    delta : pandas Series (gene -> endpoint delta of mean PCT),
        as computed by the original build.
    up, down : {band: [gene, ...]} -- the banded ruler lists, taken
        from the pandas sort of ``delta`` exactly as in the original
        (up: descending, down: ascending; nested by construction).
    a0, a1 : {band: float} -- per-band anchors: the MEDIAN raw score
        over the 0-end pool (a0) and over the 1-end pool (a1).
    bands : the bands this ruler was built at.
    n0, n1 : endpoint pool sizes the ruler was built from.
    """

    gene_space: List[str]
    delta: pd.Series
    up: Dict[int, List[str]]
    down: Dict[int, List[str]]
    a0: Dict[int, float]
    a1: Dict[int, float]
    bands: Tuple[int, ...] = BANDS
    n0: int = 0
    n1: int = 0

    def to_dict(self) -> dict:
        """JSON-friendly view, mirroring the original *_ruler.json:
        {gene_space: <count>, bands: {up_<n>/down_<n>: [...]}} plus the
        anchors the original kept only implicitly in its coordinates."""
        bands: Dict[str, List[str]] = {}
        for n in self.bands:
            bands[f"up_{n}"] = list(self.up[n])
            bands[f"down_{n}"] = list(self.down[n])
        return {
            "gene_space": len(self.gene_space),
            "genes": list(self.gene_space),
            "bands": bands,
            "anchors": {str(n): {"a0": self.a0[n], "a1": self.a1[n]}
                        for n in self.bands},
            "pool0_n": self.n0,
            "pool1_n": self.n1,
        }


def build_ruler(X0: pd.DataFrame, X1: pd.DataFrame,
                bands: Sequence[int] = BANDS) -> Ruler:
    """Build a ruler from the two endpoint pools.

    Parameters
    ----------
    X0, X1 : genes x samples expression DataFrames for the 0-end pool
        and the 1-end pool respectively.  They must share the same gene
        index (the original build takes both pools from one matrix, so
        a shared gene space is a precondition of the method).
    bands : ruler bands; defaults to the frozen (10, 20, 50, 100, 200,
        500).

    Construction (build_axis.build / common_clean.build_axis, verbatim):
    PCT is computed per sample (pooling the endpoint columns or not is
    immaterial, since PCT is a within-column operation; here each pool
    is transformed separately, which is the same numbers), delta is the
    difference of pool MEANS of PCT, the up/down lists come from the
    pandas sort of delta, and the anchors are the pool MEDIANS of the
    raw score at each band.
    """
    if list(X0.index) != list(X1.index):
        raise ValueError(
            "X0 and X1 must share the same gene index, in the same "
            "order (the original build takes both endpoint pools from "
            "a single matrix).")
    genes = list(X0.index)
    pct0 = pct_matrix(X0.values.astype(np.float64))
    pct1 = pct_matrix(X1.values.astype(np.float64))

    # Endpoint delta: mean PCT(1-pool) - mean PCT(0-pool).  (Original:
    # computed on the pooled matrix's endpoint columns; identical here
    # because PCT is per-sample.)
    delta = pd.Series(pct1.mean(axis=1) - pct0.mean(axis=1), index=genes)

    # Ruler lists via the original pandas sort path.
    ou = delta.sort_values(ascending=False)
    od = delta.sort_values()
    up = {n: list(ou.index[:n]) for n in bands}
    down = {n: list(od.index[:n]) for n in bands}

    gi = {g: i for i, g in enumerate(genes)}
    a0: Dict[int, float] = {}
    a1: Dict[int, float] = {}
    for n in bands:
        iu = [gi[g] for g in up[n]]
        idn = [gi[g] for g in down[n]]
        raw0 = pct0[iu].mean(axis=0) - pct0[idn].mean(axis=0)
        raw1 = pct1[iu].mean(axis=0) - pct1[idn].mean(axis=0)
        a0[n] = float(np.median(raw0))
        a1[n] = float(np.median(raw1))

    return Ruler(gene_space=genes, delta=delta, up=up, down=down,
                 a0=a0, a1=a1, bands=tuple(bands),
                 n0=X0.shape[1], n1=X1.shape[1])


def project_samples(X: pd.DataFrame, ruler: Ruler) -> pd.DataFrame:
    """Project samples onto a built ruler.

    X : genes x samples expression DataFrame.  It is reindexed to the
    ruler's gene space before PCT is computed (PCT divides by the
    number of genes, so the gene space must be the ruler's, exactly as
    in the original build where coordinates are computed on the axis's
    own matrix).  A ValueError is raised if any ruler gene is missing
    from X; extra genes in X are dropped by the reindex.

    Returns a DataFrame with one row per sample of X (index = X's
    columns) and columns coord_<band> for each band of the ruler, where
    coord = (raw - a0) / (a1 - a0) with the ruler's stored anchors.
    Applied to the full cohort matrix this reproduces the original
    build's coordinates.
    """
    missing = [g for g in ruler.gene_space if g not in X.index]
    if missing:
        raise ValueError(
            f"X is missing {len(missing)} of the ruler's "
            f"{len(ruler.gene_space)} genes (first missing: "
            f"{missing[:5]}); coordinates are only defined on the "
            f"ruler's gene space.")
    Xr = X.reindex(ruler.gene_space)
    pct = pct_matrix(Xr.values.astype(np.float64))
    gi = {g: i for i, g in enumerate(ruler.gene_space)}
    out = pd.DataFrame(index=list(X.columns))
    for n in ruler.bands:
        iu = [gi[g] for g in ruler.up[n]]
        idn = [gi[g] for g in ruler.down[n]]
        raw = pct[iu].mean(axis=0) - pct[idn].mean(axis=0)
        out[f"coord_{n}"] = (raw - ruler.a0[n]) / (ruler.a1[n] - ruler.a0[n])
    return out


def stratum_medians(coords: pd.DataFrame, labels: Sequence[str],
                    sequence: Sequence[str]) -> Dict[int, Dict[str, float]]:
    """Stratum medians of coordinates, as in the original build:
    {band: {stratum: median of coord_<band> over the stratum's samples}}
    for the strata in ``sequence``.  ``labels`` is aligned to the rows
    of ``coords`` (i.e. to the samples of the projected matrix)."""
    lab = np.asarray(labels)
    med: Dict[int, Dict[str, float]] = {}
    for col in coords.columns:
        n = int(col.split("_")[1])
        vals = coords[col].to_numpy(dtype=np.float64)
        med[n] = {s: float(np.median(vals[lab == s])) for s in sequence}
    return med


# ----------------------------------------------------------------------
# Frozen shape classifier (band 200)
# ----------------------------------------------------------------------

def _coerce_medians(medians, sequence):
    """Normalise the accepted classify_shape inputs to (labels, m).

    Accepted forms (documented choice):
      * dict {stratum: median} + ``sequence`` list of stratum labels;
      * dict {stratum: median} alone -- the dict's insertion order is
        taken as the judged sequence;
      * an ordered sequence of (stratum, median) pairs;
      * a plain sequence of medians + ``sequence`` labels.
    """
    if isinstance(medians, dict):
        if sequence is None:
            sequence = list(medians.keys())
        labels = list(sequence)
        m = [float(medians[s]) for s in labels]
        return labels, m
    items = list(medians)
    if items and isinstance(items[0], (tuple, list)) and len(items[0]) == 2 \
            and isinstance(items[0][0], str):
        labels = [str(s) for s, _ in items]
        if sequence is not None and list(sequence) != labels:
            raise ValueError("sequence disagrees with the (stratum, "
                             "median) pairs")
        return labels, [float(v) for _, v in items]
    if sequence is None:
        raise ValueError("a plain sequence of medians needs `sequence` "
                         "labels to name the transitions")
    labels = list(sequence)
    if len(labels) != len(items):
        raise ValueError("medians and sequence have different lengths")
    return labels, [float(v) for v in items]


def classify_shape(medians, sequence: Optional[Sequence[str]] = None) -> dict:
    """The frozen shape classifier, applied at band 200.

    Verbatim logic of build_axis.build / common_clean.classify.
    ``medians`` gives the stratum medians at band 200 in the judged
    sequence order (see _coerce_medians for the accepted forms):
    sequence[0] is the 0-end stratum, sequence[-1] the invasive
    stratum, and the advanced precursor is sequence[-2].

    With m = the medians in sequence order and steps = adjacent
    differences of m:

      * UNRESOLVED      if (number of inversions >= 2) OR
                          (any inversion < -0.20), where an inversion
                          is a step < 0;
      * else EARLY-LOADING    if m[-2] >= 0.50;
      * else JUMP-AT-INVASION if argmax(steps) is the last step AND
                          m[-2] < 0.35;
      * else GRADED.

    Margin = m[-2] - 0.50.  Invasion-step share =
    (m[-1] - m[-2]) / (m[-1] - m[0]) (NaN if the denominator is 0,
    as in the original's ``if total else nan``).
    """
    labels, m = _coerce_medians(medians, sequence)
    if len(m) < 2:
        raise ValueError("classify_shape needs at least two strata "
                         "(a 0-end and a 1-end)")
    steps = [float(b - a) for a, b in zip(m, m[1:])]
    inv_idx = [k for k, d in enumerate(steps) if d < 0]
    inv_vals = [d for d in steps if d < 0]
    adv = m[-2]
    total = m[-1] - m[0]
    share = float((m[-1] - adv) / total) if total else float("nan")
    li = int(np.argmax(steps)) if steps else -1

    if len(inv_vals) >= 2 or any(d < -0.20 for d in inv_vals):
        cls = "UNRESOLVED"
    elif adv >= 0.50:
        cls = "EARLY-LOADING"
    elif li == len(steps) - 1 and adv < 0.35:
        cls = "JUMP-AT-INVASION"
    else:
        cls = "GRADED"

    return {
        "shape_class": cls,
        "margin": float(adv - 0.50),
        "invasion_step_share": share,
        "precursor_share": float(1 - share),
        "adv_precursor_median": float(adv),
        "steps": steps,
        "n_inversions": len(inv_vals),
        "inversions": inv_idx,
        "largest_step": float(steps[li]) if steps else None,
        "largest_step_transition":
            f"{labels[li]}->{labels[li + 1]}" if steps else None,
        "sequence": labels,
        "medians": m,
    }


# ----------------------------------------------------------------------
# Preprocessing: expression filters (inputs to the construction revision)
# ----------------------------------------------------------------------

def expression_filter_counts(X: pd.DataFrame,
                             n_min_stratum: int) -> pd.Series:
    """Expression limb for count data: boolean Series over X.index,
    True where CPM >= 1 in at least ``n_min_stratum`` samples.
    CPM is computed as X / library size * 1e6 with library size the
    column sum of counts (the CPM definition of refs.infer_sex_counts).
    """
    lib = X.sum(axis=0)
    cpm = X.div(lib, axis=1) * 1e6
    return (cpm >= 1).sum(axis=1) >= n_min_stratum


def expression_filter_fpkm(X: pd.DataFrame,
                           n_min_stratum: int) -> pd.Series:
    """Expression limb for FPKM data: boolean Series over X.index,
    True where the value >= 1 in at least ``n_min_stratum`` samples
    (the form used by the reference build's FPKM axis, e.g.
    ``(X >= 1).sum(axis=1) >= 10`` in the permutation-null loaders)."""
    return (X >= 1).sum(axis=1) >= n_min_stratum


# ----------------------------------------------------------------------
# Preprocessing: sex inference (mirrors refs.py)
# ----------------------------------------------------------------------

def infer_sex_counts_fpkm(X: pd.DataFrame, unit: str):
    """Sex inference for counts / FPKM matrices.  Mirrors
    refs.infer_sex_counts.

    Markers = the subset of Y_MARKERS present in X.index.  For
    unit="cpm" the counts are first converted to CPM (X / library
    size * 1e6, library size = column sum); for unit="fpkm" the values
    are used as-is.  Score = mean over the markers; male iff
    score >= 1.

    Returns (calls, scores, markers): calls is a Series of 'M'/'F' per
    sample, scores the per-sample marker means, markers the list of
    marker genes used.  (refs.infer_sex_counts additionally returns
    the XIST values; this reference API returns the three values
    above -- read XIST from the (CPM-converted) matrix directly if
    needed.)
    """
    markers = [g for g in Y_MARKERS if g in X.index]
    assert markers, "no Y markers in space"
    if unit == "cpm":
        lib = X.sum(axis=0)
        assert (lib > 0).all()
        E = X.div(lib, axis=1) * 1e6
    elif unit == "fpkm":
        E = X
    else:
        raise ValueError(f"unit must be 'cpm' or 'fpkm', got {unit!r}")
    scores = E.loc[markers].mean(axis=0)
    calls = pd.Series(np.where(scores >= 1.0, "M", "F"), index=X.columns)
    return calls, scores, markers


def infer_sex_array(X: pd.DataFrame):
    """Sex inference for normalised array intensities.  Mirrors
    refs.infer_sex_array.

    Each gene row is z-scored across samples (row mean / row sd, with
    pandas .std, ddof=1).  Score = mean z of the Y markers present
    minus the z of XIST if XIST is present, else the marker term
    alone.  Male iff score > 0.

    Returns (calls, scores, markers, xist_missing): calls is a Series
    of 'M'/'F' per sample, scores the per-sample scores, markers the
    marker genes used, xist_missing True when XIST was absent and the
    marker term alone was used.
    """
    markers = [g for g in Y_MARKERS if g in X.index]
    assert markers, "no Y markers in space"
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
    yterm = Z.loc[markers].mean(axis=0)
    if "XIST" in Z.index:
        score = yterm - Z.loc["XIST"]
        xist_missing = False
    else:
        score = yterm
        xist_missing = True
    calls = pd.Series(np.where(score > 0, "M", "F"), index=X.columns)
    return calls, score, markers, xist_missing


# ----------------------------------------------------------------------
# Preprocessing: the construction revision (mirrors common_clean.apply_filters)
# ----------------------------------------------------------------------

def apply_construction_revision(
        X: pd.DataFrame,
        protein_coding: Iterable[str],
        chry_genes: Iterable[str],
        chrx_escape_genes: Iterable[str],
        expr_pass: Optional[pd.Series] = None):
    """Construction revision C1 + C2(iii), in order.  Mirrors
    common_clean.apply_filters line for line.

    X : genes x samples matrix on the axis's ORIGINAL gene space.
    protein_coding, chry_genes, chrx_escape_genes : the reference gene
        sets (see the module docstring for where the reference build
        obtains them: GENCODE v36 protein-coding gene_names; chrY =
        protein-coding symbols on chrY; chrX escape = protein-coding
        chrX symbols with Tukiainen et al. 2017 Combined XCI status in
        {escape, variable}).  They are inputs, never hard-coded.
    expr_pass : boolean Series over X.index for the expression limb
        (e.g. from expression_filter_counts / expression_filter_fpkm),
        or None (array data: the limb is not applicable).

    Order of the limbs:
      1. protein-coding filter;
      2. expression limb (skipped when expr_pass is None);
      3. drop the sex genes = chry_genes UNION chrx_escape_genes
         UNION {XIST}.

    Returns (filtered X, attrition dict) with the original's keys:
    space_original, dropped_not_protein_coding,
    dropped_expression_filter (None when the limb is skipped),
    dropped_sex_chromosome, dropped_chrY,
    dropped_chrX_escapee_or_XIST, space_clean.  The dropped_* counts
    are taken against the keep-set as it stands at that limb, exactly
    as in the original.
    """
    pc = set(protein_coding)
    chrY = set(chry_genes)
    chrX_esc = set(chrx_escape_genes)
    genes = list(X.index)
    is_pc = pd.Series([g in pc for g in genes], index=genes)
    keep = is_pc.copy()
    att = {"space_original": len(genes),
           "dropped_not_protein_coding": int((~is_pc).sum())}
    if expr_pass is not None:
        ep = expr_pass.reindex(genes).fillna(False)
        att["dropped_expression_filter"] = int((is_pc & ~ep).sum())
        keep &= ep
    else:
        att["dropped_expression_filter"] = None
    sex_genes = set(chrY) | set(chrX_esc) | {"XIST"}
    is_sex = pd.Series([g in sex_genes for g in genes], index=genes)
    att["dropped_sex_chromosome"] = int((keep & is_sex).sum())
    att["dropped_chrY"] = int((keep & pd.Series(
        [g in chrY for g in genes], index=genes)).sum())
    att["dropped_chrX_escapee_or_XIST"] = int((keep & pd.Series(
        [g in (set(chrX_esc) | {"XIST"}) for g in genes],
        index=genes)).sum())
    keep &= ~is_sex
    att["space_clean"] = int(keep.sum())
    return X.loc[keep], att
