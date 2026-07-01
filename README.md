# sir-epidemiology

A small, deterministic **SIR / SIRS** compartmental epidemic model integrated
with a fixed-step 4th-order Runge-Kutta solver. No dependencies.

## The equations

```
dS/dt = -beta * S * I / N + omega * R
dI/dt =  beta * S * I / N - gamma * I
dR/dt =  gamma * I        - omega * R
```

- `beta` — transmission rate
- `gamma` — recovery rate (mean infectious period = `1/gamma`)
- `omega` — waning-immunity rate; `0` gives plain SIR, `> 0` gives SIRS

Population `N = S0 + I0 + R0` is conserved. No births or deaths.

## Usage

```js
import { SIRModel, finalSize } from 'sir-epidemiology';

const model = new SIRModel({ beta: 0.5, gamma: 0.1 }); // R0 = 5
model.basicReproductionNumber;           // 5

const { t, S, I, R } = model.simulate(
  { S0: 999, I0: 1 },
  { tEnd: 100, dt: 0.25 }
);

model.peakInfection({ S0: 999, I0: 1 }); // { peakI, peakTime }

finalSize(2); // 0.7968...  (analytic final epidemic size)
```

The RK4 solver is also exported on its own if you want to integrate a
different system:

```js
import { integrate } from 'sir-epidemiology/solver';
integrate((t, [y]) => [y], [1], { h: 0.01, steps: 100 }); // y' = y
```

## Final-size relation

For a plain SIR model the fraction ever infected satisfies

```
1 - r = exp(-R0 * r)
```

`finalSize(R0, s0)` solves this by fixed-point iteration. For `R0 <= 1` it
returns 0 (no self-sustaining outbreak).

## License

Apache-2.0
