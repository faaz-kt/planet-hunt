# Step 4 v4: test rule (written before any v4 result was seen)

Written 10 Dec 2026, 18:55 IST. At this time the diagnosis run (diag_long.py, old fakes, seed 7) has not finished
and no v4 result on real data exists. Simulated stars only (no real data) were used to find the problem.

## The problem
The first cleaning of the light curve (a parabola fitted in a sliding window) pulls the trend down into a long,
shallow dip and erases part of it before the dip is protected. Simulation: a 16-h dip drops from SNR ~11 to ~6.
On real data (v3, seed-7 fakes) 16-h fakes at 1000-3500 ppm are "nothing found" far more often than 12-h ones.

## Candidates
- v4 (rescue): also protect and re-measure the 2 strongest first-pass dips at each box length >= 8 h.
- v4w (wotan): replace the cleaning with wotan's biweight filter (Hippke et al. 2019), which down-weights the dip.
The diagnosis run (seed 7, the fakes v3 was already tuned on) picks at most one candidate, or a combination.
That choice is post-hoc and will be labelled so.

## The independent test (decides whether the chosen candidate replaces v3)
Data: the same 301 sector-40 light curves, the laptop's reference stars (cache/reference_S40.pkl).
Fresh fake transits: test_step4.py injection with SEED = 2027 (new positions and new star order; same depth and
duration grid, 300 fakes). Run v3 and the candidate on exactly the same fakes.

The candidate replaces v3 only if ALL of these hold:
1. Regression stars: same result as v3 (7 of 8, the same star in REVIEW) and known planets 4 of 4.
2. Fresh fakes: (fakes kept by the candidate but not v3) minus (kept by v3 but not the candidate) >= 5,
   where kept = CANDIDATE or REVIEW at the fake's position.
3. No duration (2, 4, 8, 12, 16 h) loses more than 2 kept fakes compared with v3.
4. False alarms: on the 50 quiet stars with no fake added, CANDIDATE + REVIEW count is at most v3's + 1.
5. Speed: at most 3x v3's time per star.
If 1, 3, 4 or 5 fails: v3 stays. If only 2 fails: v3 stays, reported as "no clear gain".
Results are reported in full whichever way they come out.
