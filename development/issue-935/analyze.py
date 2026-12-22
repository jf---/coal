"""Paired base/patch comparison of inflate_sweep Part B output (coal#935).

Usage: python -I analyze.py base.csv patch.csv
A row is "bad" if any of: non-finite result; GJK Failed; EPA ran and failed; or an oracle check
off by more than GROSS_RELATIVE of the pair's size (1000x the default GJK/EPA tolerance 1e-6:
a wrong answer, not a tolerance question). Rows are paired on (case, config).
"""

import csv
import math
import sys
from collections import defaultdict

GROSS_RELATIVE = 1e-3
GJK_FAILED = 1  # details::GJK::Status::Failed
EPA_NOT_RUN = -99
EPA_DEFAULT_MAX_ITERATIONS = 64


def f(x):
    return float(x) if x not in ("", "nan", "-nan") else float("nan")


def bad_reasons(r):
    out = []
    if r["finite"] != "1":
        out.append("nonfinite")
        return out
    if int(r["gjk_status"]) == GJK_FAILED:
        out.append("gjk_failed")
    e = int(r["epa_status"])
    if e != EPA_NOT_RUN and e % 2 == 0:
        out.append(f"epa_status_{e}")
    s = f(r["scale"])
    for k in ("exact_err", "sep_err", "pen_excess"):
        v = f(r[k])
        if not math.isnan(v) and v > GROSS_RELATIVE * s:
            out.append(k)
    v = f(r["pen_consistency"])
    if not math.isnan(v) and abs(v) > GROSS_RELATIVE * s:
        out.append("pen_consistency")
    return out


def load(path):
    rows = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("B,case"):
                header = line.strip().split(",")
                break
        for r in csv.DictReader(fh, fieldnames=header):
            key = (r["case"], r["variant"], r["criterion"], r["type"], r["guess"])
            rows[key] = r
    return rows


def main(pb, pp):
    base, patch = load(pb), load(pp)
    assert base.keys() == patch.keys(), "case sets differ"
    for (k, rb), rp in zip(base.items(), (patch[k] for k in base)):
        assert (rb["family"], rb["A"], rb["B"]) == (rp["family"], rp["A"], rp["B"])

    def group(r):
        other = r["B"] if r["A"] == "cylinder" else r["A"]
        return (
            r["family"],
            other if r["family"] not in ("i935", "i935_near") else "tri935",
        )

    agg = {
        "base": defaultdict(lambda: defaultdict(float)),
        "patch": defaultdict(lambda: defaultdict(float)),
    }
    trans = defaultdict(int)
    reasons = {"base": defaultdict(int), "patch": defaultdict(int)}
    worst = {"base": defaultdict(float), "patch": defaultdict(float)}
    examples = defaultdict(list)
    for key in base:
        for name, rows in (("base", base), ("patch", patch)):
            r = rows[key]
            g = agg[name][group(r)]
            g["n"] += 1
            br = bad_reasons(r)
            g["bad"] += bool(br)
            for x in br:
                reasons[name][x] += 1
            g["gjk_it"] += int(r["gjk_iter"])
            g["gjk_it_max"] = max(g["gjk_it_max"], int(r["gjk_iter"]))
            if int(r["epa_status"]) != EPA_NOT_RUN:
                g["epa_n"] += 1
                g["epa_it"] += int(r["epa_iter"])
                g["epa_it_max"] = max(g["epa_it_max"], int(r["epa_iter"]))
                g["epa_at_max"] += int(r["epa_iter"]) >= EPA_DEFAULT_MAX_ITERATIONS
            s = f(r["scale"])
            for k in ("exact_err", "sep_err", "sep_gap", "pen_excess"):
                v = f(r[k])
                if not math.isnan(v):
                    worst[name][k] = max(worst[name][k], v / s)
        bb, bp = bool(bad_reasons(base[key])), bool(bad_reasons(patch[key]))
        trans[(bb, bp)] += 1
        if bb != bp and len(examples[(bb, bp)]) < 12:
            examples[(bb, bp)].append((key, base[key], patch[key]))

    n = len(base)
    print(f"paired rows: {n}  (cases x 54 configs)")
    print(
        f"ok->ok {trans[(False, False)]}  bad->bad {trans[(True, True)]}  "
        f"bad->ok (fixed) {trans[(True, False)]}  ok->bad (regressed) {trans[(False, True)]}"
    )
    for name in ("base", "patch"):
        print(f"{name} bad reasons: {dict(reasons[name])}")
        print(
            f"{name} worst relative: "
            + ", ".join(f"{k}={v:.3e}" for k, v in sorted(worst[name].items()))
        )
    print()
    print(
        f"{'family':18}{'vs':14}{'n':>7}{'bad b':>8}{'bad p':>8}{'gjk it b':>10}{'gjk it p':>10}"
        f"{'max b':>7}{'max p':>7}{'epa n':>7}{'epa it b':>10}{'epa it p':>10}{'max b':>7}{'max p':>7}"
        f"{'@64 b':>7}{'@64 p':>7}"
    )
    for g in sorted(agg["base"]):
        b, p = agg["base"][g], agg["patch"][g]
        epa_b = b["epa_it"] / b["epa_n"] if b["epa_n"] else 0
        epa_p = p["epa_it"] / p["epa_n"] if p["epa_n"] else 0
        print(
            f"{g[0]:18}{g[1]:14}{int(b['n']):7}{int(b['bad']):8}{int(p['bad']):8}"
            f"{b['gjk_it'] / b['n']:10.2f}{p['gjk_it'] / p['n']:10.2f}{int(b['gjk_it_max']):7}"
            f"{int(p['gjk_it_max']):7}{int(b['epa_n']):7}{epa_b:10.2f}{epa_p:10.2f}"
            f"{int(b['epa_it_max']):7}{int(p['epa_it_max']):7}{int(b['epa_at_max']):7}{int(p['epa_at_max']):7}"
        )
    for t, lst in examples.items():
        print(f"\n{'fixed' if t == (True, False) else 'regressed'} examples:")
        for key, rb, rp in lst:
            print(
                f"  {key} {rb['family']} {rb['A']}-{rb['B']}: base d={rb['dist']} {bad_reasons(rb)}"
                f" | patch d={rp['dist']} {bad_reasons(rp)}"
            )


if __name__ == "__main__":
    main(*sys.argv[1:3])
