// ============================================================
// engine.mjs — Pure functions EXTRACTED VERBATIM from
// umbrella-review.html (mahmood726-cyber/umbrellareview).
// The evidence-classification rule (Bellou/Ioannidis Class I-IV)
// is the testable operating characteristic. No edits to logic;
// only `export {...}` appended at the bottom.
// ============================================================

// --- verbatim from umbrella-review.html ---
function urNormCDF(x) {
  var t = 1 / (1 + 0.2316419 * Math.abs(x));
  var y = t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
  var p = 1 - (1 / Math.sqrt(2 * Math.PI)) * Math.exp(-0.5 * x * x) * y;
  return x >= 0 ? p : 1 - p;
}

function urIsRatio(measure) {
  return measure === 'RR' || measure === 'OR' || measure === 'HR';
}

function urComputeZP(sr) {
  var eff = parseFloat(sr.effect);
  var lo  = parseFloat(sr.ciLo);
  var hi  = parseFloat(sr.ciHi);
  if (!isFinite(eff) || !isFinite(lo) || !isFinite(hi)) return {z:NaN, p:NaN, se:NaN};
  var se, z, p;
  if (urIsRatio(sr.measure)) {
    if (lo <= 0 || hi <= 0 || eff <= 0) return {z:NaN, p:NaN, se:NaN};
    se = (Math.log(hi) - Math.log(lo)) / 3.92;
    z  = Math.log(eff) / se;
  } else {
    se = (hi - lo) / 3.92;
    z  = eff / se;
  }
  p = 2 * (1 - urNormCDF(Math.abs(z)));
  return {z:z, p:p, se:se};
}

function urClassify(sr) {
  var zp = urComputeZP(sr);
  if (!isFinite(zp.p)) return {cls:'?', label:'Unknown', badge:'badge-classns', p:NaN};
  var p    = zp.p;
  var i2   = parseFloat(sr.i2);
  var piLo = parseFloat(sr.piLo);
  var piHi = parseFloat(sr.piHi);
  var n    = parseInt(sr.n) || 0;

  var piExclNull = false;
  if (isFinite(piLo) && isFinite(piHi)) {
    piExclNull = urIsRatio(sr.measure) ? (piLo > 1 || piHi < 1) : (piLo > 0 || piHi < 0);
  }

  if (p < 1e-6 && n > 1000 && isFinite(i2) && i2 < 50 && piExclNull)
    return {cls:'I',  label:'Class I — Convincing',          badge:'badge-class1', p:p};
  if (p < 1e-6)
    return {cls:'II', label:'Class II — Highly Suggestive',  badge:'badge-class2', p:p};
  if (p < 1e-3)
    return {cls:'III',label:'Class III — Suggestive',        badge:'badge-class3', p:p};
  if (p < 0.05)
    return {cls:'IV', label:'Class IV — Weak',               badge:'badge-class4', p:p};
  return   {cls:'NS', label:'Non-significant',                    badge:'badge-classns',p:p};
}

export { urNormCDF, urIsRatio, urComputeZP, urClassify };
