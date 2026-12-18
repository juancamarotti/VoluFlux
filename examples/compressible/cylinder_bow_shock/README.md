# Supersonic flow past a cylinder (bow shock)

A Mach 3 flow meets a circular cylinder. Unlike the sharp ramp of the
[oblique-shock example](../oblique_shock/README.md), a blunt body cannot turn the
flow through an attached shock. Instead a curved **bow shock** forms, detached from
the body by a **standoff distance** Δ. Behind its central part the flow is
subsonic, comes to rest at the stagnation point on the cylinder, and accelerates
again around it. Further out the shock weakens and bends back towards the Mach
angle.

There is no closed-form solution for the whole field, but two quantities can be
checked:

- **Stagnation pressure (exact).** On the centre line the gas crosses a normal shock
  and is then brought to rest without further loss, so the pressure at the
  stagnation point is given by the Rayleigh pitot formula:
  p₀₂ / p∞ = 12.06 at Mach 3 (γ = 1.4). The normal shock itself gives p₂/p∞ = 10.33
  and M₂ = 0.475.
- **Standoff distance and shock shape (empirical).** Billig's (1967) correlation for
  cylinders, fitted to experiments: Δ/R = 0.386 exp(4.67 / M²) = 0.648 at Mach 3, and
  a hyperbolic shock shape that approaches the Mach angle far from the body.

## Setup

| | |
|---|---|
| Domain | 3.5 × 3 (upper half only), 175 × 150 squares (dx = dy = 0.02) |
| Solid | cylinder of radius R = 0.5 centred at (1.5, 0), 128-sided polygon. Only its upper half is inside the domain |
| Symmetry | the bottom side y = 0 is a slip wall, which acts as the symmetry plane |
| Mesh | 25262 cells, 72 cut, 66 small cells merged (`merge_threshold` 0.5) |
| Gas | ideal, γ = 1.4 |
| Inflow | `farfield` on the left: ρ = 1.4, p = 1 (so c = 1), u = (3, 0): Mach 3 |
| Initial state | gas at rest (ρ = 1.4, p = 1) |
| Other sides | right and top: transmissive (supersonic outflow) |
| Time | t = 0 → 10, CFL 0.4 (15540 steps, 50 s in Release). Steady from about t = 9 |

**Why start from rest.** If the domain started at Mach 3, the gas would leave the back
of the cylinder impulsively, and the approximate slip-wall pressure there would be
negative (the solver stops instead of clipping it). Starting from rest, the Mach 3
flow enters through the far-field boundary behind a start-up shock, and the flow
around the cylinder builds up gradually.

**The `farfield` boundary** holds a fixed exterior state (`boundaries.farfield`); the
flux is the Rusanov flux between the interior and that state. For supersonic inflow
this simply imposes the free stream.

## Run

```sh
./build-rel/cfd_playground run examples/compressible/cylinder_bow_shock/cylinder_bow_shock.json
python3 tools/plot_examples.py cylinder_bow_shock
```

## Result

![bow shock around the cylinder](cylinder_bow_shock.png)

Pressure (left) and Mach number (right) of the steady solution, with the lower half
mirrored. The dashed line is Billig's shock shape. The computed bow shock has the
same shape and lies slightly upstream of it. Behind the shock's central part the flow
is subsonic (dark in the Mach plot) and reaches rest at the stagnation point, where
the pressure is highest. The flow accelerates around the cylinder through expansion
fans at the shoulders and leaves a slow wake behind it.

![stagnation line](cylinder_bow_shock_profiles.png)

Pressure and Mach number along the centre line (bottom row of cells) against the
normal shock at Billig's position, and the pitot pressure. The pressure jumps across
the (smeared) shock to the normal-shock value and then rises further to the
stagnation pressure as the subsonic flow decelerates towards the cylinder.

## Comparison and grid convergence

Stagnation pressure (largest cell pressure) and standoff distance (shock taken where
the pressure passes halfway between p∞ and p₂ on the centre line):

| dx | cells per radius | p₀₂/p∞ | error | Δ | vs Billig |
|---|---|---|---|---|---|
| 0.04 | 12.5 | 11.22 | −7.0 % | 0.376 | +15.8 % |
| 0.02 (this example) | 25 | 11.63 | −3.6 % | 0.365 | +12.6 % |
| 0.01 | 50 | 11.84 | −1.8 % | 0.358 | +10.4 % |
| theory | | 12.06 (exact) | | 0.324 (empirical) | |

- The stagnation pressure converges to the exact value at first order: the error
  halves each time the grid is refined.
- The standoff distance converges more slowly and levels off about 8–10 % above
  Billig's correlation. The correlation is a fit to experiments with a scatter of
  several per cent, and the measured position depends on how the smeared shock is
  located, so this agreement is as good as can be expected from a first-order scheme.

`tests/test_verification.cpp` runs a smaller version (2 × 1.5 domain, 10 and 20 cells
per radius) on every build: the stagnation pressure must be within 15 % of the pitot
value and clearly closer on the finer grid, and the standoff within 20 % of Billig.
