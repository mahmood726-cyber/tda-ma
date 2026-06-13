// node --test truth-recovery/test-truth-recovery.mjs
// Measured invariants for the tda-ma persistent-homology yardstick. Seeded.
import assert from 'node:assert/strict';
import { describe, it } from 'node:test';
import { computeH0, markSignificant, standardize, euclideanDistanceMatrix } from './engine.mjs';
import { runCell } from './harness.mjs';

describe('engine', () => {
  it('flags >=1 significant H0 feature on a clearly two-cluster point set', () => {
    const studies = [{ effect: 0 }, { effect: 0.02 }, { effect: -0.01 }, { effect: 2 }, { effect: 2.03 }, { effect: 1.98 }];
    const z = standardize(studies, ['effect']);
    const h0 = markSignificant(computeH0(euclideanDistanceMatrix(z)));
    assert.ok(h0.filter(f => f.significant).length >= 1);
  });
});

describe('Truth-recovery (measured)', () => {
  it('CRITICAL: on truly HOMOGENEOUS data the detector flags spurious significant structure almost always', () => {
    const r8 = runCell(8, 'homogeneous', 0.05, 0, 2000, 20260613 + 8);
    const r30 = runCell(30, 'homogeneous', 0.05, 0, 2000, 20260613 + 30);
    assert.ok(r8.anySig > 0.8, `homogeneous k=8 false-structure rate ${r8.anySig}`);
    assert.ok(r30.anySig > 0.98, `homogeneous k=30 false-structure rate ${r30.anySig}`);
  });

  it('the number of spurious significant features GROWS with k (the relative 2*median rule scales with sample size)', () => {
    const r8 = runCell(8, 'homogeneous', 0.05, 0, 2000, 20260613 + 8);
    const r50 = runCell(50, 'homogeneous', 0.05, 0, 2000, 20260613 + 50);
    assert.ok(r50.meanSig > r8.meanSig + 5,
      `mean significant did not grow with k (k=8 ${r8.meanSig} -> k=50 ${r50.meanSig})`);
  });

  it('the rule cannot DISCRIMINATE structure from noise: homogeneous and 2-cluster both ~always flag', () => {
    const homo = runCell(15, 'homogeneous', 0.05, 0, 2000, 20260613 + 15);
    const two = runCell(15, 'twoCluster', 0.05, 2.0, 2000, 20260613 + 17);
    // both fire ~always -> a "significant feature" carries almost no information about real structure
    assert.ok(homo.anySig > 0.9 && two.anySig > 0.9,
      `homo ${homo.anySig} / two ${two.anySig} -- expected both near 1`);
  });
});
