import { test } from 'node:test';
import assert from 'node:assert/strict';
import { SIRModel, finalSize } from '../src/index.js';
import { integrate, rk4Step } from '../src/solver.js';

test('R0 is beta over gamma', () => {
  const m = new SIRModel({ beta: 0.6, gamma: 0.2 });
  assert.ok(Math.abs(m.basicReproductionNumber - 3) < 1e-9);
});

test('RK4 integrates exponential growth accurately', () => {
  // dy/dt = y, y(0)=1 -> y(1) = e.
  const traj = integrate((_t, [y]) => [y], [1], { h: 0.01, steps: 100 });
  const yEnd = traj[traj.length - 1].y[0];
  assert.ok(Math.abs(yEnd - Math.E) < 1e-6, `got ${yEnd}`);
});

test('RK4 single step matches a known value for dy/dt=y', () => {
  const y1 = rk4Step((_t, [y]) => [y], 0, [1], 1);
  // RK4 with h=1 approximates e as 1 + 1 + 1/2 + 1/6 + 1/24 = 2.708333...
  assert.ok(Math.abs(y1[0] - 2.7083333333) < 1e-9, `got ${y1[0]}`);
});

test('population is conserved in a plain SIR run', () => {
  const m = new SIRModel({ beta: 0.4, gamma: 0.1 });
  const { S, I, R } = m.simulate({ S0: 990, I0: 10, R0: 0 }, { tEnd: 80, dt: 0.5 });
  const N0 = 1000;
  for (let i = 0; i < S.length; i++) {
    assert.ok(Math.abs((S[i] + I[i] + R[i]) - N0) < 1e-6);
  }
});

test('an outbreak with R0<1 never grows', () => {
  const m = new SIRModel({ beta: 0.1, gamma: 0.2 }); // R0 = 0.5
  const { peakI } = m.peakInfection({ S0: 999, I0: 1 }, { tEnd: 100, dt: 0.5 });
  assert.ok(peakI <= 1 + 1e-9, `peak was ${peakI}`);
});

test('an outbreak with R0>1 has a peak above the seed', () => {
  const m = new SIRModel({ beta: 0.5, gamma: 0.1 }); // R0 = 5
  const { peakI, peakTime } = m.peakInfection({ S0: 999, I0: 1 }, { tEnd: 100, dt: 0.25 });
  assert.ok(peakI > 100, `peak was ${peakI}`);
  assert.ok(peakTime > 0);
});

test('final size: R0 <= 1 gives zero', () => {
  assert.equal(finalSize(0.9), 0);
});

test('final size for R0=2 is about 0.7968', () => {
  // Root of 1 - r = exp(-2 r).
  const r = finalSize(2);
  assert.ok(Math.abs(r - 0.796812) < 1e-4, `got ${r}`);
});

test('final size simulation roughly agrees with the analytic value', () => {
  const R0 = 3;
  const m = new SIRModel({ beta: 0.3, gamma: 0.1 }); // R0 = 3
  const { S } = m.simulate({ S0: 999999, I0: 1 }, { tEnd: 300, dt: 0.5 });
  const infectedFraction = (1000000 - S[S.length - 1]) / 1000000;
  const analytic = finalSize(R0);
  assert.ok(Math.abs(infectedFraction - analytic) < 5e-3,
    `sim=${infectedFraction} analytic=${analytic}`);
});

test('constructor rejects a non-positive gamma', () => {
  assert.throws(() => new SIRModel({ beta: 0.3, gamma: 0 }), /gamma/);
});
