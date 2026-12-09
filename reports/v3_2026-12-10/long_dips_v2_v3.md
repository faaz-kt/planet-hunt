# Step 4 v2 vs v3, same 279 observable fake transits

## Outcome per duration (CANDIDATE / REVIEW / kept = either)

| duration | n | v2 CANDIDATE | v3 CANDIDATE | v2 kept | v3 kept |
|---|---|---|---|---|---|
| 2 h | 57 | 20 (35%) | 20 (35%) | 32 (56%) | 32 (56%) |
| 4 h | 57 | 20 (35%) | 20 (35%) | 29 (51%) | 29 (51%) |
| 8 h | 57 | 16 (28%) | 17 (30%) | 30 (53%) | 30 (53%) |
| 12 h | 54 | 17 (31%) | 20 (37%) | 33 (61%) | 33 (61%) |
| 16 h | 54 | 16 (30%) | 18 (33%) | 26 (48%) | 26 (48%) |
| all | 279 | 89 (32%) | 95 (34%) | 150 (54%) | 150 (54%) |

## Every fake whose result changed

| v2 | v3 | n |
|---|---|---|
| REVIEW | CANDIDATE | 6 |

| TIC | depth ppm | dur h | v2 | v3 | v2 soft reasons |
|---|---|---|---|---|---|
| 193946535 | 5000 | 8 | REVIEW | CANDIDATE | same-time dips in some other stars (camera 2 CCD 3: 2 of 24 stars dip in cleaned flux, 12 in raw flux, median |
| 229598934 | 2000 | 12 | REVIEW | CANDIDATE | flagged points inside the dip, dip survives without them (7: coarse point, manual exclude, thruster firing, 8% |
| 346368377 | 5000 | 12 | REVIEW | CANDIDATE | same-time dips in some other stars (camera 1 CCD 3: 5 of 15 stars dip in cleaned flux, 5 in raw flux, median r |
| 357031563 | 5000 | 12 | REVIEW | CANDIDATE | same-time dips in some other stars (camera 2 CCD 2: 12 of 29 stars dip in cleaned flux, 10 in raw flux, median |
| 395019037 | 2000 | 16 | REVIEW | CANDIDATE | flagged points inside the dip, dip survives without them (7: coarse point, manual exclude, thruster firing, 14 |
| 298649457 | 3500 | 16 | REVIEW | CANDIDATE | same-time dips in some other stars (camera 2 CCD 2: 9 of 29 stars dip in cleaned flux, 8 in raw flux, median r |

Fakes that got WORSE in v3 (were CANDIDATE in v2): 0

## Long fakes (12 h and 16 h) still in REVIEW: soft reasons

v2: {'same-time dips in some other stars': 9, 'changes somewhat with cleaning': 6, 'manually excluded points inside the dip': 5, 'thruster firing nearby': 5, 'flagged points inside the dip, dip survives without them': 4, 'too big for a planet': 3, 'borderline SNR': 3, 'weaker in raw SAP flux': 2, 'V-shaped': 1}

v3: {'changes somewhat with cleaning': 6, 'manually excluded points inside the dip': 5, 'thruster firing nearby': 5, 'too big for a planet': 3, 'borderline SNR': 3, 'same-time dips in some other stars': 2, 'weaker in raw SAP flux': 2, "judged against each star's own scatter: 0 / 11)": 1, 'flagged points inside the dip, dip survives without them': 1, 'V-shaped': 1, "judged against each star's own scatter: 0 / 18)": 1}

(Note added afterwards: the two "judged against each star's own scatter" entries are the second halves of the
two "same-time dips" reasons, split apart by a "; " inside the message. The final v3 uses ", " instead.)
