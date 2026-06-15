// node --test : operating-characteristic assertions for urClassify().
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { urClassify } from './engine.mjs';
import { runScenario } from './harness.mjs';
import { makeSR } from './dgp-umbrella.mjs';

test('1. strong true effect reaches the high tier (sensitivity)', () => {
  const r = runScenario('strong', Math.log(0.65), 0.005, 20, 'none', 1500, 1001);
  assert.ok(r.highTierRate > 0.95, `expected >95% high-tier, got ${(r.highTierRate*100).toFixed(1)}%`);
});

test('2. true null with NO selection almost never reaches high tier', () => {
  const r = runScenario('null', 0, 0.01, 15, 'none', 1500, 3003);
  assert.ok(r.highTierRate < 0.01, `expected <1% high-tier under clean null, got ${(r.highTierRate*100).toFixed(1)}%`);
});

test('3. true null Class-IV "any significant" rate is near nominal alpha', () => {
  const r = runScenario('null', 0, 0.01, 15, 'none', 2000, 3003);
  // p<0.05 gate -> roughly nominal; allow generous band for I2/PI interaction
  assert.ok(r.anySigRate < 0.15, `expected modest false-sig under null, got ${(r.anySigRate*100).toFixed(1)}%`);
});

test('4. CALIBRATION GAP: publication selection inflates the convincing tier', () => {
  const clean = runScenario('null-clean', 0, 0.01, 15, 'none', 2000, 4004);
  const sel   = runScenario('null-sel',   0, 0.01, 15, 'step_strong', 2000, 4004);
  // selection must materially raise the high-tier false-positive rate
  assert.ok(sel.highTierRate > clean.highTierRate + 0.03,
    `selection should inflate high-tier FP (clean=${(clean.highTierRate*100).toFixed(1)}% sel=${(sel.highTierRate*100).toFixed(1)}%)`);
  assert.ok(sel.counts.I > 0, 'under strong selection some null outcomes reach Class I "Convincing"');
});

test('5. Class-I requires ALL gates: p<1e-6 AND n>1000 AND i2<50 AND PI excludes null', () => {
  // strong p but small N -> NOT class I (drops to II)
  const base = { measure:'RR', effect:'0.6', ciLo:'0.50', ciHi:'0.72', i2:'10', piLo:'0.45', piHi:'0.80' };
  assert.equal(urClassify({ ...base, n:'5000' }).cls, 'I', 'all gates met -> Class I');
  assert.equal(urClassify({ ...base, n:'500'  }).cls, 'II', 'N<=1000 demotes Class I to II');
  assert.equal(urClassify({ ...base, n:'5000', i2:'70' }).cls, 'II', 'high I2 demotes Class I to II');
});
