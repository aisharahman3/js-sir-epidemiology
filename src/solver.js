// Classic fixed-step 4th-order Runge-Kutta (RK4) for systems of ODEs.
// State is a flat array of numbers; `deriv(t, y)` returns dy/dt as an array
// of the same length.

export function rk4Step(deriv, t, y, h) {
  const n = y.length;
  const k1 = deriv(t, y);

  const y2 = new Array(n);
  for (let i = 0; i < n; i++) y2[i] = y[i] + 0.5 * h * k1[i];
  const k2 = deriv(t + 0.5 * h, y2);

  const y3 = new Array(n);
  for (let i = 0; i < n; i++) y3[i] = y[i] + 0.5 * h * k2[i];
  const k3 = deriv(t + 0.5 * h, y3);

  const y4 = new Array(n);
  for (let i = 0; i < n; i++) y4[i] = y[i] + h * k3[i];
  const k4 = deriv(t + h, y4);

  const out = new Array(n);
  for (let i = 0; i < n; i++) {
    out[i] = y[i] + (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
  }
  return out;
}

/**
 * Integrate `deriv` from t0 to t0 + steps*h, collecting the trajectory.
 * Returns an array of { t, y } samples including the initial state.
 */
export function integrate(deriv, y0, { t0 = 0, h = 0.1, steps = 100 } = {}) {
  if (h <= 0) throw new Error('step size must be positive');
  if (steps < 0) throw new Error('steps must be non-negative');

  const trajectory = [{ t: t0, y: y0.slice() }];
  let t = t0;
  let y = y0.slice();
  for (let s = 0; s < steps; s++) {
    y = rk4Step(deriv, t, y, h);
    t += h;
    trajectory.push({ t, y });
  }
  return trajectory;
}
