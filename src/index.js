import { integrate } from './solver.js';

/**
 * Deterministic SIR / SIRS compartmental model.
 *
 *   dS/dt = -beta * S * I / N + omega * R
 *   dI/dt =  beta * S * I / N - gamma * I
 *   dR/dt =  gamma * I        - omega * R
 *
 * beta   transmission rate (per unit time)
 * gamma  recovery rate; mean infectious period is 1/gamma
 * omega  rate of waning immunity (0 for a plain SIR model; >0 makes it SIRS)
 *
 * The population N is conserved and taken as S0 + I0 + R0. Vital dynamics
 * (births/deaths) are not modelled.
 */
export class SIRModel {
  constructor({ beta, gamma, omega = 0 } = {}) {
    if (!(beta >= 0) || !(gamma > 0)) {
      throw new Error('beta must be >= 0 and gamma must be > 0');
    }
    if (omega < 0) throw new Error('omega must be >= 0');
    this.beta = beta;
    this.gamma = gamma;
    this.omega = omega;
  }

  /**
   * The basic reproduction number R0 = beta / gamma. When R0 > 1 an outbreak
   * grows from a small seed; when R0 < 1 it dies out.
   */
  get basicReproductionNumber() {
    return this.beta / this.gamma;
  }

  /**
   * Derivative function for the solver, closed over the population size N.
   */
  _deriv(N) {
    const { beta, gamma, omega } = this;
    return (_t, [S, I, R]) => {
      const newInfections = (beta * S * I) / N;
      const recoveries = gamma * I;
      const waning = omega * R;
      return [
        -newInfections + waning,
        newInfections - recoveries,
        recoveries - waning,
      ];
    };
  }

  /**
   * Simulate from the given initial compartment sizes.
   * Returns { t: number[], S: number[], I: number[], R: number[] }.
   */
  simulate({ S0, I0, R0 = 0 }, { tEnd = 100, dt = 0.5 } = {}) {
    if (S0 < 0 || I0 < 0 || R0 < 0) {
      throw new Error('initial compartment sizes must be non-negative');
    }
    const N = S0 + I0 + R0;
    if (N <= 0) throw new Error('total population must be positive');

    const steps = Math.max(0, Math.round(tEnd / dt));
    const traj = integrate(this._deriv(N), [S0, I0, R0], { h: dt, steps });

    const t = [];
    const S = [];
    const I = [];
    const R = [];
    for (const point of traj) {
      t.push(point.t);
      S.push(point.y[0]);
      I.push(point.y[1]);
      R.push(point.y[2]);
    }
    return { t, S, I, R };
  }

  /**
   * Peak of the infectious curve: the maximum I and the time at which it
   * occurs. Handy for capacity planning.
   */
  peakInfection(initial, opts) {
    const { t, I } = this.simulate(initial, opts);
    let maxI = -Infinity;
    let at = t[0];
    for (let i = 0; i < I.length; i++) {
      if (I[i] > maxI) {
        maxI = I[i];
        at = t[i];
      }
    }
    return { peakI: maxI, peakTime: at };
  }
}

/**
 * Final epidemic size for a plain SIR model (omega = 0): the fraction of the
 * population that has been infected by the end of the outbreak, obtained by
 * solving the implicit final-size equation
 *
 *   1 - r_inf = exp(-R0 * r_inf)
 *
 * via fixed-point iteration. `s0` is the initial *susceptible fraction*
 * (default 1, i.e. an almost-fully-susceptible population).
 */
export function finalSize(R0, s0 = 1) {
  if (R0 <= 1) return 0; // no self-sustaining outbreak
  let r = 0.5;
  for (let i = 0; i < 1000; i++) {
    const next = s0 * (1 - Math.exp(-R0 * r));
    if (Math.abs(next - r) < 1e-12) return next;
    r = next;
  }
  return r;
}
