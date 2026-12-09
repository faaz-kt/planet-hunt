"""Fake transit by fake transit: what step 4 v2 and v3 said about the same fake.

Run after compare_versions.py:  python long_dips_v2_v3.py
Reads results/v2/injection_results.csv and results/v3/injection_results.csv
and writes results/long_dips_v2_v3.md (also printed).
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
KEY = ["tic", "depth_ppm", "dur_h", "tc"]


def load(tag):
    df = pd.read_csv(RES / tag / "injection_results.csv")
    df = df[df["observable"].astype(str) == "True"].copy()
    return df[KEY + ["new_outcome", "new_soft", "new_hard"]].rename(
        columns={"new_outcome": f"{tag}", "new_soft": f"{tag}_soft", "new_hard": f"{tag}_hard"})


def reasons(series):
    """Count the soft reasons (the text before any bracket)."""
    out = {}
    for s in series.fillna(""):
        for part in str(s).split("; "):
            part = part.strip()
            if part:
                k = part.split(" (")[0][:60]
                out[k] = out.get(k, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


def main():
    m = load("v2").merge(load("v3"), on=KEY, how="inner")
    lines = [f"# Step 4 v2 vs v3, same {len(m)} observable fake transits", ""]

    lines += ["## Outcome per duration (CANDIDATE / REVIEW / kept = either)", "",
              "| duration | n | v2 CANDIDATE | v3 CANDIDATE | v2 kept | v3 kept |", "|---|---|---|---|---|---|"]
    for d, g in m.groupby("dur_h"):
        c2, c3 = (g["v2"] == "CANDIDATE").sum(), (g["v3"] == "CANDIDATE").sum()
        k2 = g["v2"].isin(["CANDIDATE", "REVIEW"]).sum()
        k3 = g["v3"].isin(["CANDIDATE", "REVIEW"]).sum()
        lines.append(f"| {d:g} h | {len(g)} | {c2} ({100*c2/len(g):.0f}%) | {c3} ({100*c3/len(g):.0f}%) "
                     f"| {k2} ({100*k2/len(g):.0f}%) | {k3} ({100*k3/len(g):.0f}%) |")
    c2, c3 = (m["v2"] == "CANDIDATE").sum(), (m["v3"] == "CANDIDATE").sum()
    k2, k3 = m["v2"].isin(["CANDIDATE", "REVIEW"]).sum(), m["v3"].isin(["CANDIDATE", "REVIEW"]).sum()
    lines.append(f"| all | {len(m)} | {c2} ({100*c2/len(m):.0f}%) | {c3} ({100*c3/len(m):.0f}%) "
                 f"| {k2} ({100*k2/len(m):.0f}%) | {k3} ({100*k3/len(m):.0f}%) |")

    lines += ["", "## Every fake whose result changed", ""]
    ch = m[m["v2"] != m["v3"]]
    if ch.empty:
        lines.append("None: v2 and v3 gave the same result for every fake.")
    else:
        moves = ch.groupby(["v2", "v3"]).size().reset_index(name="n")
        lines += ["| v2 | v3 | n |", "|---|---|---|"]
        lines += [f"| {r.v2} | {r.v3} | {r.n} |" for r in moves.itertuples()]
        lines += ["", "| TIC | depth ppm | dur h | v2 | v3 | v2 soft reasons |", "|---|---|---|---|---|---|"]
        for r in ch.sort_values(["dur_h", "depth_ppm"]).itertuples():
            lines.append(f"| {r.tic} | {r.depth_ppm} | {r.dur_h:g} | {r.v2} | {r.v3} | {str(r.v2_soft)[:110]} |")

    worse = m[(m["v2"] == "CANDIDATE") & (m["v3"] != "CANDIDATE")]
    lines += ["", f"Fakes that got WORSE in v3 (were CANDIDATE in v2): {len(worse)}"]

    long_ = m[m["dur_h"] >= 12]
    lines += ["", "## Long fakes (12 h and 16 h) still in REVIEW: soft reasons", "",
              f"v2: {reasons(long_.loc[long_['v2'] == 'REVIEW', 'v2_soft'])}", "",
              f"v3: {reasons(long_.loc[long_['v3'] == 'REVIEW', 'v3_soft'])}"]

    text = "\n".join(lines) + "\n"
    (RES / "long_dips_v2_v3.md").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
