# Truth-Recovery Validation — umbrellareview

Repo: mahmood726-cyber/umbrellareview
Engine under test: umbrella-review.html (71 KB) — the in-browser umbrella-review
classifier. The umbrella/ Python package implements many auxiliary methods
(Buhlmann credibility, AMSTAR scoring, overlap/CCA, etc.) but does NOT contain
the Class I-IV credibility rule; that rule lives only in the HTML.
Date: 2026-06-15

## Verdict: GENUINE METHODS ENGINE — VALIDATED, with one documented blind spot.

urClassify() derives z and p from the reported effect + 95% CI, then applies the
Bellou/Ioannidis tiers:
  Class I  — Convincing:        p<1e-6 AND N>1000 AND I2<50% AND PI excludes null
  Class II — Highly Suggestive: p<1e-6
  Class III— Suggestive:        p<1e-3
  Class IV — Weak:              p<0.05
  NS:                           p>=0.05
This is a computed rule, not a manual table -> not FLAGGED.

## What was measured
Pure fns (urNormCDF, urIsRatio, urComputeZP, urClassify) extracted VERBATIM into
engine.mjs. dgp-umbrella.mjs draws k study-level log-RRs from known (mu,tau2) via
the shared kit DGP (_kit/dgp.mjs, optional pub-selection), pools with DL random
effects, forms a 95% PI with t_{k-1} (Cochrane v6.5), and emits the exact SR row
urClassify() consumes. harness.mjs runs 2000 reps/scenario.

## Results (2000 reps each)
Scenario                                  | I    | II  | III | IV  | NS   | High(I+II)
STRONG present (RR0.65,tau2=.005,k=20)    | 1698 | 302 |   0 |   0 |    0 | 100.0%
MODERATE present (RR0.78,tau2=.02,k=15)   |  466 | 638 | 722 | 167 |    7 |  55.2%
NULL, no selection (k=15)                 |    0 |   0 |  13 | 174 | 1813 |   0.0%
NULL + strong step-selection (k=15)       |  173 |  45 | 454 | 766 |  562 |  10.9%
NULL + Copas selection (k=15)             |    5 |   0 |  38 | 286 | 1671 |   0.3%

## Findings (as measured — honest)
1. Sensitivity good: strong low-het well-powered true effect -> high tier 100%.
2. Clean-null specificity excellent: 0% high-tier; ~9% any-sig ~ nominal alpha.
3. HEADLINE blind spot: under STRONG publication selection on a TRUE NULL, 10.9%
   reach Class I+II and 8.7% (173/2000) reach Class I "Convincing" outright. The
   Class-I gate guards N, I2, PI but has NO excess-significance / small-study test,
   so selection-fabricated tight-CI signals are promoted to the top tier. This is
   the canonical documented umbrella-review failure mode; the engine reproduces it.
4. PI and I2 gates do real work: Class I collapses to II when N<=1000 or I2>=50%
   at the same p — the multi-criterion gate is not vestigial.

## Recommendation
Ship the validation. Engine is sound for what it claims. Recommend (out of scope
here) adding the Ioannidis excess-significance test and/or a small-study check as
an extra Class-I gate; without it the "Convincing" tier has ~9% FP under selection.

## Tests
node --test -> 5/5 pass (harness.test.mjs): sensitivity, clean-null specificity,
nominal-alpha, the selection calibration gap, the multi-gate Class-I logic.
