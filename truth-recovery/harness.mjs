// ============================================================
// harness.mjs — Wire the repo's OWN urClassify() to known-truth SRs and
// MEASURE the operating characteristics of the Class I-IV rule.
//
// Two things we care about (the prompt's KEY questions):
//   (a) Does genuinely-strong evidence land in the HIGH tier (Class I/II)?
//   (b) Under the NULL (mu=0), how often does selected noise get into the
//       "convincing/highly suggestive" tiers? (false-positive rate)
// ============================================================
import { urClassify } from './engine.mjs';
import { makeSR } from './dgp-umbrella.mjs';

export function runScenario(label, mu_log, tau2, k, scenario, reps, seed0) {
  const counts = { I: 0, II: 0, III: 0, IV: 0, NS: 0, '?': 0 };
  for (let r = 0; r < reps; r++) {
    const sr = makeSR(mu_log, tau2, k, scenario, seed0 + r * 7919);
    const cls = urClassify(sr).cls;
    counts[cls] = (counts[cls] || 0) + 1;
  }
  const hi = (counts.I + counts.II) / reps;       // "convincing/highly suggestive"
  const sig = (reps - counts.NS - counts['?']) / reps;
  return { label, mu_log, tau2, k, scenario, reps, counts, highTierRate: hi, anySigRate: sig };
}

export function runAll(reps = 2000) {
  const out = [];
  // Strong true effect, low heterogeneity, many studies -> should reach high tier
  out.push(runScenario('STRONG present, low-tau, k=20', Math.log(0.65), 0.005, 20, 'none', reps, 1001));
  // Moderate true effect
  out.push(runScenario('MODERATE present, mod-tau, k=15', Math.log(0.78), 0.02, 15, 'none', reps, 2002));
  // TRUE NULL, no selection -> high-tier rate should be ~0
  out.push(runScenario('NULL, no selection, k=15', 0, 0.01, 15, 'none', reps, 3003));
  // TRUE NULL + strong publication selection -> the dangerous case
  out.push(runScenario('NULL + strong selection, k=15', 0, 0.01, 15, 'step_strong', reps, 4004));
  out.push(runScenario('NULL + Copas selection, k=15', 0, 0.01, 15, 'copas_strong', reps, 5005));
  return out;
}

if (import.meta.url === `file://${process.argv[1]}` || process.argv[1]?.endsWith('harness.mjs')) {
  const res = runAll(2000);
  for (const r of res) {
    console.log(`\n${r.label}`);
    console.log(`  counts:`, r.counts);
    console.log(`  high-tier (I+II): ${(r.highTierRate*100).toFixed(1)}%   any-sig: ${(r.anySigRate*100).toFixed(1)}%`);
  }
}
