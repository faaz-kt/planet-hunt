"""
Where do long fake transits get lost?  (run after compare_versions.py has downloaded the data)
    python diag_long.py
For every observable 8/12/16-h fake from the injection test (same seed, same stars), records:
  rank1   rank of the fake among the first-pass dips (0 = strongest); None = not among them
  snr1    first-pass SNR at the fake (before protecting it from the cleaning)
  snr_or  SNR at the fake if it is protected with its TRUE position and length (the best the search could do)
  v3, v4  level and verdict of step 4 v3 and the v4 candidate
Writes results/diag_long.csv and prints a summary of why v3 loses them.
"""
import csv, os, shutil, sys, warnings, random, importlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
SEED = int(os.environ.get("DIAG_SEED", "7"))

def setup():
    shutil.copy(HERE / "versions" / "step4_v3.py", HERE / "step4_single_transits.py")
    for v in ("v4", "v4w"):
        shutil.copy(HERE / "versions" / f"step4_{v}.py", HERE / f"step4_{v}.py")

def near(events, tc, D):
    for k, e in enumerate(events):
        if abs(e[1] - tc) < 0.5 * max(D, e[2]) + 1 / 24:
            return k, e[0]
    return None, None

def one(task):
    import step4_single_transits as s4, step4_v4 as s4b, step4_v4w as s4w, test_step4 as T
    tic, dep, dur, tc = task
    data = T.load_cached(tic)
    D = dur / 24
    if not T.observable(data["t"], tc, D):
        return None
    fake = dict(data)
    shape = T.transit_shape(data["t"], tc, D, dep / 1e6)
    fake["f"], fake["sap"] = data["f"] * shape, data["sap"] * shape
    t, f = fake["t"], fake["f"]
    ev1, _ = s4.scan(t, f, np.zeros(t.size, bool))
    rank1, snr1 = near(ev1, tc, D)
    evo, _ = s4.scan(t, f, np.abs(t - tc) < 0.75 * D)
    _, snr_or = near(evo, tc, D)
    row = dict(tic=tic, depth_ppm=dep, dur_h=dur, tc=round(tc, 3), rank1=rank1,
               snr1=None if snr1 is None else round(snr1, 1), snr_oracle=None if snr_or is None else round(snr_or, 1))
    for tag, mod in (("v3", s4), ("v4", s4b), ("v4w", s4w)):
        res, _ = mod.search(fake)
        here = "time" in res and abs(res["time"] - tc) < 0.5 * max(D, res["duration_hours"] / 24) + 1 / 24
        lvl = res["level"]
        if lvl in ("CANDIDATE", "REVIEW", "REJECT") and not here:
            lvl = "OTHER DIP"
        row[f"{tag}_level"], row[f"{tag}_verdict"] = lvl, (res.get("verdict") or "")[:160]
        row[f"{tag}_snr"], row[f"{tag}_bump"] = res.get("snr"), res.get("bump_snr")
    return row

def quiet_one(tic):
    import step4_single_transits as s4, step4_v4 as s4b, step4_v4w as s4w, test_step4 as T
    data = T.load_cached(tic)
    return dict(tic=tic, **{tag: mod.search(data)[0].get("verdict", "")[:120] for tag, mod in (("v3", s4), ("v4", s4b), ("v4w", s4w))})

def main():
    setup()
    sys.path.insert(0, str(HERE))
    import test_step4 as T
    stars = T.quiet_stars()
    rng = random.Random(SEED)
    combos = [(dep, dur) for dep in T.DEPTHS_PPM for dur in T.DURATIONS_H for _ in range(T.PER_BIN)]
    rng.shuffle(combos)
    tasks = []
    for i, (dep, dur) in enumerate(combos):
        tic = stars[i % len(stars)]
        tt = T.load_cached(tic)["t"]
        tasks.append((tic, dep, dur, rng.uniform(tt.min() + 0.3, tt.max() - 0.3)))
    tasks = [x for x in tasks if x[2] in (8, 12, 16)]
    print(f"{len(stars)} quiet stars, {len(tasks)} fakes of 8/12/16 h (seed {SEED})", flush=True)
    with ProcessPoolExecutor(2) as pool:
        rows = [r for r in pool.map(one, tasks, chunksize=2) if r]
        quiet = list(pool.map(quiet_one, stars))
    out = HERE / "results"; out.mkdir(exist_ok=True)
    with open(out / f"diag_long_seed{SEED}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    lines = [f"# Long-dip diagnosis (seed {SEED})", ""]
    kept = lambda rs, tag: sum(r[f"{tag}_level"] in ("CANDIDATE", "REVIEW") for r in rs)
    cand = lambda rs, tag: sum(r[f"{tag}_level"] == "CANDIDATE" for r in rs)
    lines += ["| length | fakes | v3 kept (CAND) | v4 rescue kept (CAND) | v4w wotan kept (CAND) |", "|---|---|---|---|---|"]
    for d in (8, 12, 16):
        rs = [r for r in rows if r["dur_h"] == d]
        lines.append(f"| {d} h | {len(rs)} | {kept(rs,'v3')} ({cand(rs,'v3')}) | {kept(rs,'v4')} ({cand(rs,'v4')}) | {kept(rs,'v4w')} ({cand(rs,'v4w')}) |")
    lost = [r for r in rows if r["v3_level"] == "NOTHING" and r["depth_ppm"] >= 1000]
    def why(r):
        if r["snr_oracle"] is None or r["snr_oracle"] < 7.5:
            return "too weak even when perfectly protected"
        if r["rank1"] is None or r["rank1"] >= 3:
            return "strong enough, but not among the 3 dips protected"
        if "bumps" in r["v3_verdict"]:
            return "noise bumps as big"
        return "strong enough and protected, still lost (SNR after refining)"
    lines += ["", "## v3 'nothing found' at >= 1000 ppm, by cause", ""]
    for d in (8, 12, 16):
        rs = [r for r in lost if r["dur_h"] == d]
        c = {}
        for r in rs: c[why(r)] = c.get(why(r), 0) + 1
        lines.append(f"- {d} h ({len(rs)}): " + "; ".join(f"{k}: {v}" for k, v in c.items()))
    for v in ("v4", "v4w"):
        lines += ["", f"## v3 -> {v} changes", ""]
        for r in rows:
            if r["v3_level"] != r[f"{v}_level"]:
                lines.append(f"- TIC {r['tic']} {r['dur_h']} h {r['depth_ppm']} ppm: {r['v3_level']} -> {r[f'{v}_level']} ({r[f'{v}_verdict'][:80]})")
    lines += ["", "## Quiet stars, no fake added (false alarms)", ""]
    for tag in ("v3", "v4", "v4w"):
        c = {}
        for q in quiet:
            k = q[tag].split(":")[0]; c[k] = c.get(k, 0) + 1
        lines.append(f"- {tag}: {c}")
    for q in quiet:
        for v in ("v4", "v4w"):
            if q["v3"] != q[v]:
                lines.append(f"  - TIC {q['tic']}: v3 '{q['v3'][:60]}' -> {v} '{q[v][:60]}'")
    (out / f"diag_long_seed{SEED}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
