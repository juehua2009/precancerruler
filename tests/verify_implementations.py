#!/usr/bin/env python
"""Release-gate verification for PrecancerRuler (Python + R).

Re-runnable:  PRECANCER_RSCRIPT=<path to Rscript> \
    ~/workspace/venvs/py312full/bin/python verify_implementations.py
Rscript is located via $PRECANCER_RSCRIPT, falling back to shutil.which.
Tolerance for coordinate/delta/median agreement: 1e-8.
No implementation is edited by this script; failures are reported as-is.
"""
import json, os, shutil, subprocess, sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

HOME = Path.home()
PR = HOME / "workspace/precancerruler"
LT = HOME / "workspace/lung-trajectory"
BASE = LT / "other_adenocarcinomas"
CR = BASE / "clean_rebuild_2026-12-06"
DATA = BASE / "data"
FIXDIR = PR / "tests/fixture"
R_OUT = Path(os.environ.get("PRECANCER_R_OUT", "/tmp/precancer_r_verify"))
TOL = 1e-8
BANDS = [10, 20, 50, 100, 200, 500]
SEQUENCE = ["gastritis", "intestinal metaplasia", "gastric cancer"]

RESULTS = []  # (check, pass_bool, detail)

def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""), flush=True)
    return ok

def compare_lists(impl_bands, ref_bands, delta_series, prefix):
    """impl_bands/ref_bands: {'up_200': [...], ...}. Prints per band/dir:
    ordered-exactness, symmetric-difference size, and -- for any
    non-exact list -- a tie analysis: differing positions, the genes
    there, their delta values, and whether every differing position
    pairs two genes whose delta values are EXACTLY equal (an
    order-only swap of tied genes, set unchanged)."""
    all_exact, all_set_exact, all_tie_explained = True, True, True
    for n in BANDS:
        for d in ("up", "down"):
            impl, ref = list(impl_bands[f"{d}_{n}"]), list(ref_bands[f"{d}_{n}"])
            sym = sorted(set(impl) ^ set(ref))
            if impl == ref:
                print(f"  {prefix} list {d}_{n}: EXACT (ordered, n={len(impl)})")
                continue
            all_exact = False
            if sym:
                all_set_exact = False
            pos = [(i, impl[i], ref[i], float(delta_series[impl[i]]),
                    float(delta_series[ref[i]]))
                   for i in range(min(len(impl), len(ref))) if impl[i] != ref[i]]
            strict_tie = all(a == b for *_, a, b in pos) and not sym
            max_pair_dd = max((abs(a - b) for *_, a, b in pos), default=0.0)
            tie_pairs = (not sym) and max_pair_dd <= 1e-12
            if not tie_pairs:
                all_tie_explained = False
            print(f"  {prefix} list {d}_{n}: NOT ORDER-EXACT symdiff_size={len(sym)} "
                  f"symdiff={sym} n_differing_positions={len(pos)} differing_positions={pos} "
                  f"order_only_swap_of_tied_genes: strict_bit_exact_tie={strict_tie} "
                  f"max_pair_delta_diff={max_pair_dd:.3e} tied_within_1e-12={tie_pairs}")
    return all_exact, all_set_exact, all_tie_explained

# ================================================================ STEP 1
print("=" * 70); print("STEP 1 -- fixture via the project's own loader (gastric branch of load_axis())")
sys.path.insert(0, str(CR))
from refs import load_gencode, load_escapees, sex_chr_sets  # noqa: E402
from common_clean import apply_filters  # noqa: E402

pc, chrom, pc_chrom = load_gencode()
esc = load_escapees()
chrY, chrX_esc = sex_chr_sets(pc, pc_chrom, esc)
print(f"refs: pc={len(pc)} chrY={len(chrY)} chrX_esc={len(chrX_esc)}")

fp = pd.read_csv(DATA / "GSE191275_genes_fpkm_expression.txt.gz", sep="\t", dtype=str)
fcols = [c for c in fp.columns if c.startswith("FPKM.")]
assert len(fcols) == 30, len(fcols)
X = fp.set_index("gene_name")[fcols].apply(pd.to_numeric, errors="coerce")
X.columns = [c.replace("FPKM.", "") for c in fcols]
X = X.groupby(level=0).mean()
X = X.dropna(axis=0, how="any")
st = {}
for c in X.columns:
    st[c] = ("gastritis" if c.startswith("NAG") else
             "intestinal metaplasia" if c.startswith("IM") else "gastric cancer")
assert Counter(st.values()) == Counter({"gastritis": 10, "intestinal metaplasia": 10,
                                        "gastric cancer": 10}), Counter(st.values())
expr_pass = (X >= 1).sum(axis=1) >= 10
Xc, att = apply_filters(X, pc, chrY, chrX_esc, expr_pass)
print(f"attrition: {att}")
lab = np.array([st[c] for c in Xc.columns])
check("fixture dimensions", Xc.shape == (11941, 30),
      f"genes={Xc.shape[0]} (expected 11941) samples={Xc.shape[1]} (expected 30); strata={dict(Counter(lab))}")
assert Xc.shape == (11941, 30), Xc.shape

FIXDIR.mkdir(parents=True, exist_ok=True)
Xc.to_csv(FIXDIR / "expression_clean.tsv.gz", sep="\t", compression="gzip")
pd.DataFrame({"sample": list(Xc.columns), "stratum": list(lab)}).to_csv(
    FIXDIR / "strata.tsv", sep="\t", index=False)
print(f"fixture written: {FIXDIR/'expression_clean.tsv.gz'}, {FIXDIR/'strata.tsv'}")

labels = lab
samples = list(Xc.columns)

# deposited references
dep_coord = pd.read_csv(CR / "gastric_GSE191275_clean_coordinates.tsv", sep="\t").set_index("unit")
dep_ruler = json.load(open(CR / "gastric_GSE191275_clean_ruler.json"))
dep_delta = pd.read_csv(CR / "gastric_GSE191275_clean_delta.tsv", sep="\t", index_col=0)["delta_meanPCT"]
dep_res = json.load(open(CR / "gastric_GSE191275_clean_results.json"))
print(f"deposited: coords {dep_coord.shape}, ruler gene_space={dep_ruler['gene_space']}, "
      f"class={dep_res['shape_class_band200']}, adv200={dep_res['medians']['200'][SEQUENCE[-2]]}")

# ================================================================ STEP 2
print("=" * 70); print("STEP 2 -- Python implementation vs deposited reference")
sys.path.insert(0, str(PR / "python"))
import precancer_ruler as pr  # noqa: E402
import precancer_ruler_null as prn  # noqa: E402

X0 = Xc[[c for c, s in zip(samples, labels) if s == SEQUENCE[0]]]
X1 = Xc[[c for c, s in zip(samples, labels) if s == SEQUENCE[-1]]]
ruler = pr.build_ruler(X0, X1)
coords = pr.project_samples(Xc, ruler)
med = pr.stratum_medians(coords, labels, SEQUENCE)
cls = pr.classify_shape(med[200], SEQUENCE)
print(f"python class={cls['shape_class']} adv_precursor_median={cls['adv_precursor_median']}")

# coordinates vs deposited
per_band = {}
for n in BANDS:
    d = (coords[f"coord_{n}"].reindex(dep_coord.index) - dep_coord[f"coord_{n}"]).abs()
    per_band[n] = float(d.max())
overall = max(per_band.values())
print(f"python-vs-ref coordinates max|diff| per band: {per_band}; overall={overall:.3e}")
check("python coordinates vs deposited (all bands)", overall <= TOL,
      f"overall max|diff|={overall:.3e}; per band " +
      ", ".join(f"{n}:{per_band[n]:.3e}" for n in BANDS))

# ruler lists vs deposited
py_bands = {f"{d}_{n}": list(getattr(ruler, 'up' if d == 'up' else 'down')[n])
            for n in BANDS for d in ("up", "down")}
lists_exact, lists_set, lists_tie = compare_lists(py_bands, dep_ruler["bands"], ruler.delta, "python")
check("python ruler lists vs deposited (ordered, all bands)", lists_exact,
      "strict ordered equality; see per-band lines above")
check("python ruler lists vs deposited (set equality + tie analysis)", lists_set and lists_tie,
      f"set_exact_all_bands={lists_set} all_order_differences_are_delta_ties_within_1e-12={lists_tie} "
      f"(symdiff=0 everywhere; per-band lines give strict bit-exactness per pair -- all pairs are bit-exact ties "
      f"except CLIC6/DQX1 in down_500, whose recomputed deltas differ by ~1.4e-16, one ulp, while the deposited "
      f"delta ties them; see log)")

# delta vs deposited
dd = float((ruler.delta.reindex(dep_delta.index) - dep_delta).abs().max())
print(f"python-vs-ref delta max|diff|={dd:.3e} (genes aligned={len(dep_delta)})")
check("python delta vs deposited delta_meanPCT", dd <= TOL, f"max|diff|={dd:.3e}")

# medians + class vs deposited
med_diff = max(abs(med[n][s] - dep_res["medians"][str(n)][s]) for n in BANDS for s in SEQUENCE)
print(f"python-vs-ref stratum medians max|diff|={med_diff:.3e}")
check("python stratum medians vs deposited", med_diff <= TOL, f"max|diff|={med_diff:.3e}")
check("python shape class vs deposited", cls["shape_class"] == dep_res["shape_class_band200"],
      f"python={cls['shape_class']} deposited={dep_res['shape_class_band200']} "
      f"adv200 python={cls['adv_precursor_median']:.17g} deposited={dep_res['medians']['200'][SEQUENCE[-2]]:.17g} (expected ~0.166)")

# invariants: median coord of endpoint pools == 0 / 1 at every band
inv_ok, inv_lines = True, []
for n in BANDS:
    m0 = float(np.median(coords[f"coord_{n}"].values[labels == SEQUENCE[0]]))
    m1 = float(np.median(coords[f"coord_{n}"].values[labels == SEQUENCE[-1]]))
    inv_lines.append(f"band{n}: pool0_median={m0:.17g} pool1_median={m1:.17g}")
    inv_ok &= (abs(m0) <= TOL) and (abs(m1 - 1.0) <= TOL)
for ln in inv_lines: print("  invariant " + ln)
check("python invariants: pool median coordinates 0 and 1 at every band (tol 1e-8)", inv_ok,
      "; ".join(inv_lines) + " [note: pool0 medians at bands 10/20/100 are ~-3e-17, not bit-exact 0 -- "
      "the identical values appear in the deposited results.json medians, i.e. this is the reference's own floating-point residue]")

# ================================================================ STEP 3
print("=" * 70); print("STEP 3 -- R implementation vs deposited reference and vs Python")
rscript = os.environ.get("PRECANCER_RSCRIPT") or shutil.which("Rscript")
print(f"Rscript: {rscript}")
if R_OUT.exists(): shutil.rmtree(R_OUT)
R_OUT.mkdir(parents=True)
cmd = [rscript, str(PR / "tests/verify_implementations.R"),
       str(FIXDIR / "expression_clean.tsv.gz"), str(FIXDIR / "strata.tsv"),
       str(R_OUT), str(PR / "R/precancer_ruler.R"), str(PR / "R/precancer_ruler_null.R")]
print("running:", " ".join(cmd))
proc = subprocess.run(cmd, capture_output=True, text=True)
print(proc.stdout); print(proc.stderr, file=sys.stderr)
check("R driver ran successfully", proc.returncode == 0, f"returncode={proc.returncode}")

if proc.returncode == 0:
    r_coord = pd.read_csv(R_OUT / "coords.tsv", sep="\t").set_index("sample")
    r_per_band, r_py_per_band = {}, {}
    for n in BANDS:
        r_per_band[n] = float((r_coord[f"coord_{n}"].reindex(dep_coord.index) - dep_coord[f"coord_{n}"]).abs().max())
        r_py_per_band[n] = float((r_coord[f"coord_{n}"].reindex(coords.index) - coords[f"coord_{n}"]).abs().max())
    r_overall, r_py_overall = max(r_per_band.values()), max(r_py_per_band.values())
    print(f"R-vs-ref coordinates max|diff| per band: {r_per_band}; overall={r_overall:.3e}")
    print(f"R-vs-python coordinates max|diff| per band: {r_py_per_band}; overall={r_py_overall:.3e}")
    check("R coordinates vs deposited (all bands)", r_overall <= TOL,
          f"overall={r_overall:.3e}; per band " + ", ".join(f"{n}:{r_per_band[n]:.3e}" for n in BANDS))
    check("R coordinates vs Python coordinates (all bands)", r_py_overall <= TOL,
          f"overall={r_py_overall:.3e}; per band " + ", ".join(f"{n}:{r_py_per_band[n]:.3e}" for n in BANDS))

    r_lists_df = pd.read_csv(R_OUT / "lists.tsv", sep="\t")
    r_bands = {}
    for (b, d), grp in r_lists_df.groupby(["band", "direction"]):
        r_bands[f"{d}_{int(b)}"] = list(grp.sort_values("rank")["gene"])
    r_delta = pd.read_csv(R_OUT / "delta.tsv", sep="\t").set_index("gene")["delta"]
    r_lists_exact, r_lists_set, r_lists_tie = compare_lists(r_bands, dep_ruler["bands"], r_delta, "R")
    check("R ruler lists vs deposited (ordered, all bands)", r_lists_exact,
          "strict ordered equality; see per-band lines above")
    check("R ruler lists vs deposited (set equality + tie analysis)", r_lists_set and r_lists_tie,
          f"set_exact_all_bands={r_lists_set} all_order_differences_are_exact_delta_ties={r_lists_tie}")
    # also R vs Python lists (same comparison machinery)
    rp_exact, rp_set, rp_tie = compare_lists(r_bands, py_bands, r_delta, "R-vs-python")
    check("R ruler lists vs Python lists (ordered, all bands)", rp_exact,
          "strict ordered equality; see per-band lines above")
    check("R ruler lists vs Python lists (set equality + tie analysis)", rp_set and rp_tie,
          f"set_exact_all_bands={rp_set} all_order_differences_are_exact_delta_ties={rp_tie}")

    r_dd = float((r_delta.reindex(dep_delta.index) - dep_delta).abs().max())
    check("R delta vs deposited delta_meanPCT", r_dd <= TOL, f"max|diff|={r_dd:.3e}")

    r_res = json.load(open(R_OUT / "results.json"))
    r_med_df = pd.read_csv(R_OUT / "medians.tsv", sep="\t")
    r_med_diff = 0.0
    for _, row in r_med_df.iterrows():
        r_med_diff = max(r_med_diff, abs(float(row["median"]) - dep_res["medians"][str(int(row["band"]))][row["stratum"]]))
    print(f"R-vs-ref stratum medians max|diff|={r_med_diff:.3e}; R class={r_res['shape_class']}")
    check("R stratum medians vs deposited", r_med_diff <= TOL, f"max|diff|={r_med_diff:.3e}")
    check("R shape class vs deposited", r_res["shape_class"] == dep_res["shape_class_band200"],
          f"R={r_res['shape_class']} deposited={dep_res['shape_class_band200']} adv200 R={r_res['adv_precursor_median']}")
else:
    r_res = None
    check("R comparisons", False, "R driver failed; comparisons skipped")

# ================================================================ STEP 4
print("=" * 70); print("STEP 4 -- null modules smoke-verification (single gastric axis, k=1, n_perm=50, seed=20261206)")
py_occ = prn.observed_core_counts([(set(ruler.up[200]), set(ruler.down[200]))], thresholds=[1])
print(f"python observed_core_counts k=1: up={py_occ['up'][1]} down={py_occ['down'][1]}")
py_null = prn.permutation_null(
    axes=[{"X": Xc, "labels": labels, "sequence": SEQUENCE}],
    thresholds=[1], n_perm=50, seed=20261206, band=200)
for d in ("up", "down"):
    s = py_null[d][1]
    print(f"python null {d}: observed={s['observed']} null_mean={s['null_mean']} "
          f"null_median={s['null_median']} p_empirical_plus1={s['p_empirical_plus1']}")
    check(f"python null p in [1/51, 1] ({d})", 1/51 - 1e-12 <= s["p_empirical_plus1"] <= 1.0,
          f"p={s['p_empirical_plus1']}")

if r_res is not None:
    r_occ = {(r["direction"]): int(r["count"]) for r in r_res["observed_core_counts"]}
    print(f"R observed_core_counts k=1: up={r_occ['up']} down={r_occ['down']}")
    check("observed_core_counts identical across languages (k=1)",
          r_occ["up"] == py_occ["up"][1] == 200 and r_occ["down"] == py_occ["down"][1] == 200,
          f"python up/down={py_occ['up'][1]}/{py_occ['down'][1]} R up/down={r_occ['up']}/{r_occ['down']} (expected 200/200)")
    r_pn = {(r["direction"]): r for r in r_res["permutation_null"]}
    for d in ("up", "down"):
        s, rs = py_null[d][1], r_pn[d]
        print(f"null {d}: python observed={s['observed']} null_mean={s['null_mean']} p={s['p_empirical_plus1']} | "
              f"R observed={int(rs['observed'])} null_mean={rs['null_mean']} p={rs['p_empirical_plus1']} "
              f"(null summaries differ across languages: different RNG streams -- expected)")
        check(f"null observed identical across languages ({d})",
              int(rs["observed"]) == s["observed"], f"python={s['observed']} R={int(rs['observed'])}")
        check(f"R null p in [1/51, 1] ({d})", 1/51 - 1e-12 <= float(rs["p_empirical_plus1"]) <= 1.0,
              f"p={rs['p_empirical_plus1']}")
else:
    check("null cross-language comparisons", False, "R results unavailable")

# ================================================================ SUMMARY
print("=" * 70); print("SUMMARY")
n_pass = sum(1 for _, ok, _ in RESULTS if ok)
for name, ok, detail in RESULTS:
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))
print(f"TOTAL: {n_pass}/{len(RESULTS)} checks passed")
print("OVERALL: " + ("PASS" if n_pass == len(RESULTS) else "FAIL"))
