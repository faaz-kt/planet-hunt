# Step 4 v3 test run, 10 Dec 2026

- **Where:** Google Colab, branch `step4-v3-test`, script `compare_versions.py` (v2 and v3 run one after the other
  on the same machine and the same data). Per-fake comparison: `long_dips_v2_v3.py`.
- **Data:** 301 sector-40 SPOC 2-minute light curves (every star in `single_log.csv`, plus the test stars), each checked
  to be complete (> 1.5 MB). The reference stars for the same-time check came from the laptop's
  `cache/reference_S40.pkl` (sha256 starts 7eddd6bdabd2ec37).
- **First try without that file:** the same-time check can't run without it, so v2 and v3 differed only by the flags
  change (3 more CANDIDATEs). With the file, Colab's v2 matched the laptop's v2 run exactly (89 CANDIDATE, 61 REVIEW).
- **Result:** `comparison.md`, `long_dips_v2_v3.md`, `injection_recovery.md` (v3; "OLD" there is the pre-November
  pipeline). Every regression and planet line (16 of them) was identical for v2 and v3.
- **Caveat:** both v3 changes were designed after looking at the v2 injection results, and tested on the same fake
  transits. The next 200-star survey is the independent check.
