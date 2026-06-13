// ============================================================
// harness.mjs -- Truth-recovery yardstick for tda-ma.
//
// tda-ma applies persistent homology to a meta-analysis: it builds a distance
// matrix over studies and reports "significant" H0 features (persistent connected
// components = clusters) and H1 features (loops). A feature is flagged
// significant by a RELATIVE rule: persistence > 2 * median persistence. The
// honest question (same family as meta-entropy multimodality / dpma over-
// fragmentation): on HOMOGENEOUS data (one true cluster, no real topological
// structure), does this relative rule flag spurious significant features from
// sampling noise?
//
// Estimand: a homogeneous meta-analysis has ONE cluster -> 0 significant H0
// features (no real between-cluster gaps). A 2-subgroup meta-analysis has ONE
// real gap -> 1 significant H0 feature. We measure both, using the app's OWN
// computePersistence (engine.mjs, verbatim).
//
// Truth-first: every number printed comes from seeded simulation here.
// Run:  node truth-recovery/harness.mjs --reps 3000
// ============================================================

import { computeH0, markSignificant, standardize, euclideanDistanceMatrix } from './engine.mjs';

const BASE_SEED = 20260613;
function makeRng(seed) { let a = seed >>> 0; return function () { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
function randn(rng) { let u1 = rng(), u2 = rng(); if (u1 < 1e-12) u1 = 1e-12; return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2); }

function gen(rng, k, scenario, tau, gap, seLo = 0.08, seHi = 0.30) {
  const studies = [];
  for (let i = 0; i < k; i++) {
    const se = Math.exp(Math.log(seLo) + (Math.log(seHi) - Math.log(seLo)) * rng());
    let mean = 0;
    if (scenario === 'twoCluster') mean = (i < k / 2 ? -gap / 2 : gap / 2);
    const effect = mean + tau * randn(rng) + se * randn(rng);
    studies.push({ effect });
  }
  return studies;
}

// significant H0 features via the app's own computePersistence.
function sigH0(studies) {
  const z = standardize(studies, ['effect']);
  const D = euclideanDistanceMatrix(z);
  const h0 = markSignificant(computeH0(D));   // H0 = clusters (shipped significance rule)
  return h0.filter(f => f.significant && isFinite(f.persistence)).length;
}

export function runCell(k, scenario, tau, gap, reps, seed0) {
  const rng = makeRng(seed0);
  let anySig = 0, sigSum = 0, multiSig = 0;
  for (let r = 0; r < reps; r++) {
    const s = sigH0(gen(rng, k, scenario, tau, gap));
    if (s >= 1) anySig++;
    if (s >= 2) multiSig++;
    sigSum += s;
  }
  return { anySig: +(anySig / reps).toFixed(3), meanSig: +(sigSum / reps).toFixed(2),
           multiSig: +(multiSig / reps).toFixed(3) };
}

const isMain = process.argv[1]?.endsWith('harness.mjs');
if (isMain) {
  const i = process.argv.indexOf('--reps');
  const reps = i >= 0 ? Number(process.argv[i + 1]) : 3000;
  const t0 = Date.now();
  console.log(`\n# Truth-recovery yardstick -- tda-ma (persistent-homology cluster detection)`);
  console.log(`reps=${reps}/cell  tau=0.05  seed=${BASE_SEED}\n`);
  console.log('## FALSE structure on HOMOGENEOUS data (1 true cluster -> 0 significant H0 features)\n');
  console.log('  k | P(>=1 sig) | mean sig | P(>=2 sig)');
  for (const k of [8, 15, 30, 50]) {
    const r = runCell(k, 'homogeneous', 0.05, 0, reps, BASE_SEED + k);
    console.log(`${String(k).padStart(3)} | ${String(r.anySig).padStart(9)} | ${String(r.meanSig).padStart(8)} | ${String(r.multiSig).padStart(9)}`);
  }
  console.log('\n## POWER on 2-CLUSTER data (1 real gap -> expect >=1 significant H0 feature)\n');
  console.log('  k  gap | P(>=1 sig)');
  for (const k of [15, 30]) for (const gap of [1.0, 2.0]) {
    const r = runCell(k, 'twoCluster', 0.05, gap, reps, BASE_SEED + k + gap);
    console.log(`${String(k).padStart(3)} ${String(gap).padStart(4)} | ${String(r.anySig).padStart(9)}`);
  }
  console.log(`\n(homogeneous P(>=1 sig) is the FALSE-structure rate -- ideally ~0. ${((Date.now() - t0) / 1000).toFixed(1)}s)`);
}
