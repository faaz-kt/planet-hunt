"""
Compare step 4 v2 and v3 on the same data:  python compare_versions.py

1. Downloads the NASA TESS light curves the tests need (about 300 stars, sector 40) into ./data_home/
   inside this folder, so nothing is written elsewhere on your computer. Safe to stop and restart.
2. Runs the step-4 tests with v2, then with v3, on exactly the same data.
3. Writes results_to_send.zip (both test outputs + a short comparison). Send that file back.

Needs internet. Takes roughly 30-60 minutes, mostly downloading.
"""
import csv
import os
import re
import shutil
import subprocess
import sys
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOME = HERE / "data_home"                       # stands in for the user folder while the tests run
LK_DIR = HOME / ".cache" / "lightkurve"
LK_CACHE = LK_DIR / "mastDownload" / "TESS"
RESULTS = HERE / "results"
EXTRA_TICS = [356602976, 399912515, 451788144, 279916080, 41602482, 229742371, 259271084, 141533801,
              138131958, 362215490, 296079775, 198099774]   # regression + REVIEW stars


def needed_tics():
    rows = list(csv.DictReader(open(HERE / "single_log.csv", encoding="utf-8-sig")))
    tics = [int(r["tic"]) for r in rows
            if r.get("sector") == "40" and not (r.get("verdict") or "").startswith("skipped")]
    return sorted(set(tics) | set(EXTRA_TICS))


MIN_BYTES = 1_500_000      # a complete sector-40 2-minute light curve is about 2.05 MB; smaller = cut off


def say(*args, **kw):
    """print that survives the download code closing sys.stdout (the terminal itself stays open)."""
    kw.setdefault("flush", True)
    try:
        print(*args, **kw)
    except ValueError:
        sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
        print(*args, **kw)


def have(tic):
    return any(p.stat().st_size >= MIN_BYTES for p in LK_CACHE.glob(f"*s0040-{tic:016d}*/*lc.fits"))


def fetch_one(tic):
    import lightkurve as lk
    if have(tic):
        return tic, "already here"
    for attempt in range(4):
        for d in LK_CACHE.glob(f"*s0040-{tic:016d}*"):     # remove any cut-off copy first
            shutil.rmtree(d, ignore_errors=True)
        try:
            res = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author="SPOC", exptime=120, sector=40)
            if len(res) == 0:
                return tic, "no 2-minute data"
            res[0].download(quality_bitmask="none", download_dir=str(LK_DIR))
            if have(tic):
                return tic, "downloaded"
        except Exception:
            pass
        time.sleep(5 * 2 ** attempt)
    return tic, "failed: incomplete download"


def fetch_all():
    tics = needed_tics()
    LK_DIR.mkdir(parents=True, exist_ok=True)
    say(f"Step 1: TESS light curves for {len(tics)} stars (sector 40) -> {LK_DIR}")
    counts, t0 = {}, time.time()
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = [pool.submit(fetch_one, t) for t in tics]
        for k, fut in enumerate(as_completed(futures), 1):
            tic, status = fut.result()
            key = status.split(":")[0]
            counts[key] = counts.get(key, 0) + 1
            if status.startswith("failed"):
                say(f"   TIC {tic}: {status}")
            if k % 25 == 0 or k == len(tics):
                say(f"   {k}/{len(tics)} ({(time.time() - t0) / 60:.1f} min) {counts}", flush=True)
    bad = [p for p in LK_CACHE.glob("*/*lc.fits") if p.stat().st_size < MIN_BYTES]
    for p in bad:                       # never let a cut-off file into the tests
        shutil.rmtree(p.parent, ignore_errors=True)
    say(f"   complete light curves: {sum(1 for p in LK_CACHE.glob('*/*lc.fits'))}; removed {len(bad)} cut-off files")
    return counts


def run_tests(tag):
    shutil.copy(HERE / "versions" / f"step4_{tag}.py", HERE / "step4_single_transits.py")
    shutil.rmtree(HERE / "__pycache__", ignore_errors=True)
    out = RESULTS / (tag + os.environ.get("RUN_SUFFIX", ""))
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, HOME=str(HOME), USERPROFILE=str(HOME), PYTHONIOENCODING="utf-8",
               MPLCONFIGDIR=str(HOME / ".matplotlib"))
    say(f"\nStep 2: tests with step 4 {tag} (about 10 minutes)")
    with open(out / "test_output.txt", "w", encoding="utf-8") as fh:
        p = subprocess.Popen([sys.executable, "-u", "test_step4.py", "all"], cwd=HERE, env=env,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             encoding="utf-8", errors="replace")
        for line in p.stdout:
            say(line, end="")
            fh.write(line)
        p.wait()
    for name in ("injection_recovery.md", "injection_recovery.png", "injection_results.csv"):
        src = HERE / "reports" / name
        if src.exists():
            shutil.move(str(src), str(out / name))
    return p.returncode


def summary(tag):
    out = RESULTS / (tag + os.environ.get("RUN_SUFFIX", ""))
    text = (out / "test_output.txt").read_text(encoding="utf-8", errors="replace") if (out / "test_output.txt").exists() else ""
    m = re.search(r"(\d+) of (\d+) as expected", text)
    reg = f"{m.group(1)}/{m.group(2)}" if m else "?"
    ok = len(re.findall(r"^\s+OK\s+.*, new:", text, re.M))
    miss = len(re.findall(r"^\s+MISS .*, new:", text, re.M))
    row = {"version": tag, "regression": reg, "planets kept": f"{ok}/{ok + miss}"}
    csv_path = out / "injection_results.csv"
    if csv_path.exists():
        rows = [r for r in csv.DictReader(open(csv_path, encoding="utf-8")) if r.get("observable") == "True"]
        kept = lambda rs: f"{100 * sum(r['new_outcome'] in ('CANDIDATE', 'REVIEW') for r in rs) / max(len(rs), 1):.0f}% of {len(rs)}"
        row["injection kept (all)"] = kept(rows)
        cand = lambda rs: f"{100 * sum(r['new_outcome'] == 'CANDIDATE' for r in rs) / max(len(rs), 1):.0f}%"
        for d in ("2", "4", "8", "12", "16"):
            sub = [r for r in rows if r["dur_h"] == d]
            row[f"{d} h kept (CANDIDATE)"] = f"{kept(sub)} ({cand(sub)})"
        row["CANDIDATE only (all)"] = f"{100 * sum(r['new_outcome'] == 'CANDIDATE' for r in rows) / max(len(rows), 1):.0f}%"
    return row


def main():
    counts = fetch_all()
    tags = sys.argv[1:] or ["v2", "v3"]
    codes = {tag: run_tests(tag) for tag in tags}
    shutil.copy(HERE / "versions" / f"step4_{tags[0]}.py", HERE / "step4_single_transits.py")
    rows = [summary(t) for t in tags]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    md = ["# step 4: " + " vs ".join(tags) + " on the same computer and data (fake-transit seed " + os.environ.get("INJ_SEED", "7") + ")", "",
          f"Downloads: {counts}. Test exit codes: {codes}.", "",
          "| " + " | ".join(keys) + " |", "|" + "---|" * len(keys)]
    md += ["| " + " | ".join(str(r.get(k, "")) for k in keys) + " |" for r in rows]
    (RESULTS / "comparison.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    say("\n" + "\n".join(md))
    with zipfile.ZipFile(HERE / "results_to_send.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for p in RESULTS.rglob("*"):
            if p.is_file():
                z.write(p, p.relative_to(HERE))
    say(f"\nDone. Send back: {HERE / 'results_to_send.zip'}")
    say(f"(The downloaded data is in {HOME}; delete that folder when you're finished.)")


if __name__ == "__main__":
    main()
