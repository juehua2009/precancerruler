#!/usr/bin/env python
"""PrecancerRuler -- gene-sharing label-permutation null.

Generalised from the PERMUTE and REPORT sections of
    lung-trajectory/analysis_paper/split_cross_cancer/
        permutation_null_lineage_core.py
(the lineage-core label-permutation null, 2026-12-06), which replaced
the earlier uniform-draw null as the gate for the cross-axis
"lineage core" claims.

THE NULL, exactly as in the original: within each axis independently,
the sample stratum labels are permuted (stratum sizes preserved by
construction), the endpoint pools are rebuilt from the permuted
labels, the endpoint delta is recomputed from that axis's PCT matrix,
and the top-band up/down lists are retaken.  PCT is computed ONCE per
axis up front (as the original does -- PCT is a per-sample operation,
so label permutation cannot change it).  The null therefore preserves
each dataset's gene-gene correlation structure and expression
distribution; only the label-to-sample assignment is randomised.

TIE-HANDLING ASYMMETRY (inherited from the original, stated in its
header and preserved deliberately here): the OBSERVED lists use the
sort path of precancer_ruler.build_ruler (pandas sort of the delta),
while the PERMUTED lists take the top-band SET by numpy argpartition
on the delta -- up: argpartition(-d, band-1)[:band]; down:
argpartition(d, band-1)[:band] -- with boundary ties resolved by
argpartition's deterministic order.

Per direction (up / down) and threshold k, the statistic is the CORE
COUNT: the number of genes present in >= k axes' lists.  The report
follows the original's ``summ``: observed, null mean / median / p95 /
max, n_null_ge_obs, and
    p_empirical_plus1 = (n_null_ge_obs + 1) / (n_perm + 1)
(the original also reports p_empirical_raw = ge / n_perm; it is
included here as well).

Randomness: a single numpy.random.default_rng(seed) drives the whole
run, consumed replicate by replicate, axis by axis, in input order --
the same consumption pattern as the original (rng.permutation of each
axis's label array).  Note the original interleaved its two rosters
within each replicate; here axes are consumed strictly in the order
given, so exact replicate streams match the original only when the
axes are passed in that same interleaved order.  The null's
distribution does not depend on axis order.

Dependencies: numpy, pandas, scipy only (via precancer_ruler).
No file paths are read or written by this module.
"""

from __future__ import annotations

from collections import Counter
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
import pandas as pd

try:  # imported as a sibling module (the layout of this package)
    from precancer_ruler import pct_matrix
except ImportError:  # imported as part of a package
    from .precancer_ruler import pct_matrix

__all__ = ["observed_core_counts", "permutation_null"]

#: Defaults of the original null (SEED / N_PERM in
#: permutation_null_lineage_core.py; its band was fixed at 200).
DEFAULT_SEED = 20261206
DEFAULT_N_PERM = 500
DEFAULT_BAND = 200


def observed_core_counts(axes_lists: Sequence[Tuple[Iterable[str],
                                                    Iterable[str]]],
                         thresholds: Iterable[int]) -> Dict[str, Dict[int, int]]:
    """Core counts of a set of observed per-axis ruler lists.

    axes_lists : list of (up_set, down_set), one per axis -- e.g. the
        band-200 lists of precancer_ruler.build_ruler, which uses the
        original's pandas sort path.
    thresholds : iterable of k values.

    Returns {"up": {k: n_genes in >= k axes' up lists},
             "down": {k: n_genes in >= k axes' down lists}}.
    (The original's core_count(): a Counter over the roster's lists,
    counting genes with count >= threshold.)
    """
    thresholds = list(thresholds)
    out: Dict[str, Dict[int, int]] = {}
    for direction, pos in (("up", 0), ("down", 1)):
        c: Counter = Counter()
        for pair in axes_lists:
            for g in set(pair[pos]):
                c[g] += 1
        out[direction] = {k: int(sum(1 for v in c.values() if v >= k))
                          for k in thresholds}
    return out


def _axis_parts(axis) -> Tuple[pd.DataFrame, np.ndarray, List[str]]:
    """Extract (expression DataFrame, labels array, sequence) from one
    axis specification.  Accepted forms:

      * dict with keys "X" (or "expression"), "labels" (or "lab"),
        "sequence" (or "seq");
      * any object with attributes .X / .expression, .labels / .lab,
        .sequence / .seq.

    ``labels`` is aligned to the columns of the expression DataFrame;
    sequence[0] is the 0-end label and sequence[-1] the 1-end label.
    """
    def pick(*names):
        for nm in names:
            if isinstance(axis, dict):
                if nm in axis:
                    return axis[nm]
            elif hasattr(axis, nm):
                return getattr(axis, nm)
        raise ValueError(f"axis specification lacks any of {names}: "
                         f"{type(axis)}")

    X = pick("X", "expression")
    labels = np.asarray(pick("labels", "lab"))
    sequence = list(pick("sequence", "seq"))
    if labels.shape[0] != X.shape[1]:
        raise ValueError("labels must be aligned to the columns of the "
                         f"expression matrix ({labels.shape[0]} labels vs "
                         f"{X.shape[1]} samples)")
    if len(sequence) < 2:
        raise ValueError("sequence needs at least a 0-end and a 1-end label")
    return X, labels, sequence


def _summarise(null_counts: np.ndarray, observed: int) -> dict:
    """The original REPORT section's summ(), verbatim statistics."""
    ge = int((null_counts >= observed).sum())
    n = len(null_counts)
    return {
        "observed": int(observed),
        "null_mean": float(null_counts.mean()),
        "null_median": float(np.median(null_counts)),
        "null_p95": float(np.percentile(null_counts, 95)),
        "null_max": int(null_counts.max()),
        "n_null_ge_obs": ge,
        "p_empirical_raw": ge / n,
        "p_empirical_plus1": (ge + 1) / (n + 1),
    }


def permutation_null(axes: Sequence,
                     thresholds: Iterable[int],
                     n_perm: int = DEFAULT_N_PERM,
                     seed: int = DEFAULT_SEED,
                     band: int = DEFAULT_BAND) -> dict:
    """Gene-sharing label-permutation null over a roster of axes.

    Parameters
    ----------
    axes : list of axis specifications (see _axis_parts): each with an
        expression DataFrame (genes x samples), a labels array aligned
        to its columns, and a sequence whose first element is the
        0-end label and whose last is the 1-end label.  Axes may have
        different gene spaces; core counts are taken over gene symbols.
    thresholds : iterable of k values; the core count at k is the
        number of genes present in >= k axes' lists.
    n_perm : number of permutation replicates (original: 500).
    seed : seed of numpy.random.default_rng (original: 20261206).
    band : ruler band at which the up/down lists are taken
        (original: 200).

    Observed lists: computed from the true labels by the sort path of
    precancer_ruler.build_ruler (pandas sort of the endpoint delta,
    up descending / down ascending, first ``band`` genes).

    Permuted lists: per replicate and per axis, the label array is
    permuted with rng.permutation (sizes preserved), the endpoint
    delta is recomputed from the axis's precomputed PCT matrix, and
    the top-band SETS are taken by argpartition exactly as in the
    original: up = argpartition(-d, band-1)[:band],
    down = argpartition(d, band-1)[:band].

    Returns
    -------
    dict with keys "up" and "down", each mapping threshold k to a
    summary dict {observed, null_mean, null_median, null_p95,
    null_max, n_null_ge_obs, p_empirical_raw, p_empirical_plus1},
    plus run metadata under "seed", "n_perm" and "band".
    """
    thresholds = list(thresholds)
    if band < 1:
        raise ValueError(f"band must be >= 1, got {band}")

    # ---- per-axis preparation: PCT once up front (as the original),
    # ---- observed lists by the build_ruler sort path.
    prepared = []
    observed_lists: List[Tuple[set, set]] = []
    for axis in axes:
        X, lab, seq = _axis_parts(axis)
        genes = list(X.index)
        if band > len(genes):
            raise ValueError(
                f"band {band} exceeds the gene space ({len(genes)} "
                f"genes); argpartition at band-1 is undefined there")
        pct = pct_matrix(X.values.astype(np.float64))
        i0 = np.where(lab == seq[0])[0]
        i1 = np.where(lab == seq[-1])[0]
        if len(i0) == 0 or len(i1) == 0:
            raise ValueError(f"axis has an empty endpoint pool "
                             f"(0-end {seq[0]!r}: {len(i0)}, "
                             f"1-end {seq[-1]!r}: {len(i1)})")
        delta = pd.Series(pct[:, i1].mean(axis=1) - pct[:, i0].mean(axis=1),
                          index=genes)
        up_obs = set(delta.sort_values(ascending=False).index[:band])
        dn_obs = set(delta.sort_values().index[:band])
        observed_lists.append((up_obs, dn_obs))
        prepared.append({
            "pct": pct, "lab": lab, "seq": seq, "genes": genes,
            "n0": int(len(i0)), "n1": int(len(i1)),
        })

    observed = observed_core_counts(observed_lists, thresholds)

    # ---- PERMUTE (original, generalised): one rng for the whole run;
    # ---- per replicate, per axis, permute labels and retake the
    # ---- top-band sets by argpartition.
    rng = np.random.default_rng(seed)
    null_counts: Dict[str, Dict[int, np.ndarray]] = {
        d: {k: np.empty(n_perm, dtype=np.int64) for k in thresholds}
        for d in ("up", "down")}

    for rep in range(n_perm):
        cnt_up: Counter = Counter()
        cnt_dn: Counter = Counter()
        for ax in prepared:
            lab, pct, genes = ax["lab"], ax["pct"], ax["genes"]
            plab = lab[rng.permutation(len(lab))]
            j0 = plab == ax["seq"][0]
            j1 = plab == ax["seq"][-1]
            assert int(j0.sum()) == ax["n0"] and int(j1.sum()) == ax["n1"]
            d = pct[:, j1].mean(axis=1) - pct[:, j0].mean(axis=1)
            up_i = np.argpartition(-d, band - 1)[:band]
            dn_i = np.argpartition(d, band - 1)[:band]
            assert len(up_i) == band and len(dn_i) == band
            for gi in up_i:
                cnt_up[genes[gi]] += 1
            for gi in dn_i:
                cnt_dn[genes[gi]] += 1
        for k in thresholds:
            null_counts["up"][k][rep] = \
                int(sum(1 for v in cnt_up.values() if v >= k))
            null_counts["down"][k][rep] = \
                int(sum(1 for v in cnt_dn.values() if v >= k))

    # ---- REPORT (original summ()).
    out: dict = {"seed": seed, "n_perm": n_perm, "band": band}
    for direction in ("up", "down"):
        out[direction] = {
            k: _summarise(null_counts[direction][k], observed[direction][k])
            for k in thresholds}
    return out
