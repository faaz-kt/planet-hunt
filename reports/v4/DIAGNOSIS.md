# Step 4 v4: diagnosis result (10 Dec 2026, ~19:25 IST) — v3 stays

Real data: 301 sector-40 light curves, the original seed-7 fakes (the 8, 12 and 16 h ones: 57 / 54 / 54 observable).
No reference-star file in this run, so the same-time check was skipped for all three versions alike.
Full table: results/diag_long_seed7.md and .csv in the Colab run.

## Where v3 loses long fakes (>= 1000 ppm, "nothing found")
| length | lost | too weak even when protected at the TRUE position and length | not among the 3 protected dips | noise bumps as big |
|---|---|---|---|---|
| 8 h | 7 | 5 | 0 | 2 |
| 12 h | 2 | 1 | 1 | 0 |
| 16 h | 11 | 9 | 0 | 2 |

So on real stars the cleaning is NOT what loses them (that was a simulation-only effect: the simulated stars wobbled
more than real quiet ones). 9 of the 11 lost 16-h fakes stay below SNR 7.5 even with perfect protection: the
star's own slow noise on 16-h timescales is as big as the dip. No honest change to the cleaning can find them.

## The two candidates (kept = CANDIDATE or REVIEW, in brackets CANDIDATE)
| length | v3 | v4 rescue | v4w wotan biweight |
|---|---|---|---|
| 8 h | 30 (17) | 29 (17) | 28 (20) |
| 12 h | 33 (21) | 33 (21) | 30 (19) |
| 16 h | 26 (18) | 26 (18) | 22 (14) |
| quiet stars, no fake: REJECT | 7 of 50 | 14 of 50 | 3 of 50 |

- v4 rescue: no fake gained; one lost (a noise dip it rescued beat the fake); twice as many noise dips reach the checks.
- v4w wotan: 9 fewer kept fakes; fewer noise dips reach the checks (7 -> 3). Not better for this search.
Neither candidate earns the independent test written in TEST_RULE.md, so that test was not run and v3 stays.

## What this means
Long single dips in TESS are limited by the stars' own slow variability, not by a bug in the cleaning. This is a
known limit worth stating: shallow (<~2000 ppm) dips longer than ~12 h are mostly below the noise in one sector.
