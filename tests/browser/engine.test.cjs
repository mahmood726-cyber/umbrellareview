'use strict';
// Regression tests for the browser engine inside app/umbrella.html (run: node --test tests/browser/).
// Each test was written to FAIL on commit 968a8a4 before the corresponding fix.
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');

function engine() {
  const html = fs.readFileSync(path.join(__dirname, '..', '..', 'app', 'umbrella.html'), 'utf8');
  const code = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]).join('\n');
  const el = () => ({ value: '', innerHTML: '', textContent: '', disabled: false, style: {}, classList: { add() {}, remove() {}, contains() { return false; } },
    addEventListener() {}, querySelectorAll() { return []; }, setAttribute() {} });
  const ctx = vm.createContext({ console, Math, JSON, Number, String, Array, Object, Set, Map, isFinite, parseFloat, parseInt,
    alert() {}, localStorage: { getItem() { return null; }, setItem() {} }, Plotly: { newPlot() {} },
    document: { getElementById: el, querySelectorAll() { return []; }, addEventListener() {}, body: el() } });
  vm.runInContext(code, ctx);
  return (expr, data) => { ctx.__in = data; return JSON.parse(JSON.stringify(vm.runInContext(expr, ctx))); };
}
const E = engine();
const allYes = () => Object.fromEntries(Array.from({ length: 16 }, (_, i) => [String(i + 1), 'yes']));

test('AMSTAR-2 critical domains are items 2, 4, 7, 9, 11, 13, 15 (Shea 2017, Box 1)', () => {
  const i15 = allYes(); i15['15'] = 'no';
  const r15 = E('scoreAmstar("x", __in)', i15);
  assert.equal(r15.n_critical_flaw, 1); assert.equal(r15.confidence, 'Low');
  const i1 = allYes(); i1['1'] = 'no';
  const r1 = E('scoreAmstar("x", __in)', i1);
  assert.equal(r1.n_critical_flaw, 0); assert.equal(r1.confidence, 'High');
});

test('AMSTAR-2: "partial yes" and NA on non-critical items are not weaknesses', () => {
  const it = allYes(); it['3'] = 'partial'; it['5'] = 'partial'; it['12'] = 'NA';
  assert.equal(E('scoreAmstar("x", __in)', it).confidence, 'High');
});

test('95% intervals use qnorm(0.975), not 1.96', () => {
  const revs = [{ review_id: 'A', theta: 0, se: 100, ci_lo: -196, ci_hi: 196 }, { review_id: 'B', theta: 0, se: 100, ci_lo: -196, ci_hi: 196 }];
  const c = E('computeConcordance(__in)', revs);
  assert.equal(c.quality_weighted_ci[1], 195.9964);
});

test('a CI bound of exactly 0 is used, not replaced by SE = 0.1', () => {
  const revs = [{ review_id: 'A', theta: 0.2, ci_lo: 0, ci_hi: 0.4 }, { review_id: 'B', theta: -0.1, ci_lo: -0.3, ci_hi: 0.1 }];
  assert.equal(E('computeConcordance(__in)', revs).meta_meta_theta, 0.05);
});

test('a review with neither SE nor CI is refused, not pooled with SE = 0.1', () => {
  const revs = [{ review_id: 'A', theta: 0.2, ci_lo: 0.05, ci_hi: 0.35 }, { review_id: 'B', theta: -0.1 }];
  const c = E('computeConcordance(__in)', revs);
  assert.ok(c.error, 'expected a refusal'); assert.equal(c.meta_meta_theta, undefined);
});

test('CCA is not computable (not 0 / Slight) when the reviews carry no study ids', () => {
  const o = E('computeOverlap(__in)', [{ study_ids: [] }, { study_ids: [] }]);
  assert.equal(o.cca, null); assert.notEqual(o.groove, 'Slight');
  const revs = [{ review_id: 'A', theta: 0.2, ci_lo: 0.05, ci_hi: 0.35 }, { review_id: 'B', theta: 0.1, ci_lo: -0.1, ci_hi: 0.3 }];
  const u = E('runUmbrella(__in)', revs);
  const ev = u.discordance.factors.find(f => f.factor === 'Evidence base');
  assert.equal(ev.contribution, 0);
});

test('study ids are matched after trimming surrounding whitespace', () => {
  const o = E('computeOverlap(__in)', [{ study_ids: ['101', ' 102'] }, { study_ids: ['101 ', '102'] }]);
  assert.equal(o.n_unique_studies, 2); assert.equal(o.cca, 1);
});
