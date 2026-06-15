// ============================================================
// dgp-umbrella.mjs — Build KNOWN-TRUTH umbrella-review SR rows.
//
// Each umbrella-review "outcome" is one whole meta-analysis. We use the
// shared kit DGP (_kit/dgp.mjs) to draw k study-level effects from a known
// (mu, tau2) with optional publication selection, then pool them with
// standard inverse-variance random-effects (DerSimonian-Laird) and form a
// 95% prediction interval with t_{k-1} (Cochrane v6.5). The resulting row
// {measure,effect,ciLo,ciHi,i2,n,piLo,piHi} is exactly the input the repo's
// own urClassify() consumes. Effects are on the log scale; we exponentiate
// to an RR row so the repo's ratio branch is exercised.
//
// mu is on the LOG scale (log RR). mu=0 => true null (RR=1).
// N (total participants) is synthesised from each study's variance so that
// genuinely-precise meta-analyses get large N — matching how umbrella
// reviews use "total N > 1000" as a Class-I gate.
// ============================================================
import { makeRng, generate } from '../../_kit/dgp.mjs';

// inverse-normal SE per study is sqrt(vi); approximate per-study N as
// N_study ~ 4 / vi  (variance of a log-RR ~ 4/N for a balanced 2x2 with
// event fraction ~0.5). This is the standard rough inversion and only needs
// to be monotone in precision for the N>1000 gate to behave sensibly.
function totalN(vi) {
  return Math.round(vi.reduce((s, v) => s + 4 / Math.max(v, 1e-6), 0));
}

// Student-t quantile (two-sided 0.975) via Cornish-Fisher-free direct:
// use a small lookup + Hill's approximation for df>=2.
function qt975(df) {
  if (df < 1) return Infinity;
  const z = 1.959963985;            // qnorm(0.975)
  // Hill 1970 approximation, good to ~1e-3 for df>=2
  const g1 = (z ** 3 + z) / 4;
  const g2 = (5 * z ** 5 + 16 * z ** 3 + 3 * z) / 96;
  const g3 = (3 * z ** 7 + 19 * z ** 5 + 17 * z ** 3 - 15 * z) / 384;
  const g4 = (79 * z ** 9 + 776 * z ** 7 + 1482 * z ** 5 - 1920 * z ** 3 - 945 * z) / 92160;
  return z + g1 / df + g2 / df ** 2 + g3 / df ** 3 + g4 / df ** 4;
}

// DerSimonian-Laird random-effects pool of log-effects yi with variances vi.
function poolDL(yi, vi) {
  const k = yi.length;
  const wFE = vi.map(v => 1 / v);
  const sumWFE = wFE.reduce((a, b) => a + b, 0);
  const muFE = yi.reduce((s, y, i) => s + wFE[i] * y, 0) / sumWFE;
  const Q = yi.reduce((s, y, i) => s + wFE[i] * (y - muFE) ** 2, 0);
  const sumW2 = wFE.reduce((s, w) => s + w * w, 0);
  const C = sumWFE - sumW2 / sumWFE;
  const tau2 = Math.max(0, (Q - (k - 1)) / Math.max(C, 1e-12));
  const I2 = Q > k - 1 ? Math.max(0, (Q - (k - 1)) / Q) * 100 : 0;
  const wRE = vi.map(v => 1 / (v + tau2));
  const sumWRE = wRE.reduce((a, b) => a + b, 0);
  const muRE = yi.reduce((s, y, i) => s + wRE[i] * y, 0) / sumWRE;
  const seRE = Math.sqrt(1 / sumWRE);
  // 95% prediction interval (log scale), t_{k-1}
  const tcrit = qt975(k - 1);
  const sePI = Math.sqrt(seRE * seRE + tau2);
  return {
    muRE, seRE, tau2, I2,
    ciLo: muRE - 1.959963985 * seRE,
    ciHi: muRE + 1.959963985 * seRE,
    piLo: muRE - tcrit * sePI,
    piHi: muRE + tcrit * sePI,
  };
}

// Build ONE umbrella-review SR row from a known (mu_log, tau2).
export function makeSR(mu_log, tau2, k, scenario, seed,
                       { seLo = 0.05, seHi = 0.35 } = {}) {
  const rng = makeRng(seed);
  const { yi, vi } = generate(mu_log, tau2, k, scenario, rng, { seLo, seHi });
  const pooled = poolDL(yi, vi);
  const n = totalN(vi);
  // exponentiate to an RR row (repo ratio branch). Effect = exp(muRE) etc.
  return {
    measure: 'RR',
    effect: String(Math.exp(pooled.muRE)),
    ciLo:   String(Math.exp(pooled.ciLo)),
    ciHi:   String(Math.exp(pooled.ciHi)),
    i2:     String(pooled.I2),
    n:      String(n),
    piLo:   String(Math.exp(pooled.piLo)),
    piHi:   String(Math.exp(pooled.piHi)),
    _truth: { mu_log, tau2, present: Math.abs(mu_log) > 1e-9 },
  };
}

export { poolDL, totalN, qt975 };
