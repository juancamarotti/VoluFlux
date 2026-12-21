# Cylinder in a channel (incompressible, Re = 20 and Re = 100)

Fluid enters a channel with a parabolic velocity profile and flows around a circular
cylinder placed slightly below the centre line. This is the benchmark of
**Schäfer & Turek (1996)**, for which many codes agreed on narrow intervals for the
forces on the cylinder. It tests everything at once: inflow and outflow, cut cells
along a curved wall, the force on the solid, and (at Re = 100) accuracy in time.

- **Re = 20:** the flow is steady, with two small recirculation zones behind the
  cylinder.
- **Re = 100:** the wake is unstable. Vortices leave the cylinder alternately from
  the top and the bottom (a Kármán vortex street), and the lift oscillates.

The Reynolds number uses the mean inflow velocity Ū (2/3 of the peak) and the
diameter D = 0.1: Re = ŪD/ν. Coefficients are C = 2F/(ρŪ²D), and the Strouhal number
is the shedding frequency f as St = fD/Ū.

## Setup

| | Re = 20 (`cylinder_re20.json`) | Re = 100 (`cylinder_re100.json`) |
|---|---|---|
| Peak / mean inflow velocity | 0.3 / 0.2 | 1.5 / 1.0 |
| Time | 0 → 8 (7174 steps) | 0 → 8 (20964 steps) |

| | Both |
|---|---|
| Domain | 2.2 × 0.41, 440 × 82 squares (h = 0.005, 20 cells per diameter) |
| Solid | cylinder of diameter 0.1 at (0.2, 0.2), polygon with 128 sides |
| Fluid | ρ = 1, ν = 0.001 |
| Scheme | second order: `linear` convection, `ssp_rk2`, CFL 0.5 |
| Boundaries | left: parabolic `inflow`; right: `outflow`; top and bottom: `no_slip_wall` |

## Run

```sh
./build-rel/cfd_playground run examples/incompressible/cylinder_wake/cylinder_re20.json
./build-rel/cfd_playground run examples/incompressible/cylinder_wake/cylinder_re100.json
python3 tools/plot_cylinder.py
```

The runs took about 2 and 5 minutes in Release on 8 threads (Intel i9-14900K, with other jobs running). For a quick look, use
220 × 41 squares with `dx` = `dy` = 0.01, which is several times faster. Open
`out_re100/run.pvd` in ParaView to watch the vortices form.

## Result

| | 10 cells per diameter | 20 cells per diameter | Reference interval |
|---|---|---|---|
| Re = 20, drag coefficient | 5.569 | **5.574** | 5.57 – 5.59 |
| Re = 20, lift coefficient | 0.032 | **0.0102** | 0.0104 – 0.0110 |
| Re = 100, maximum drag coefficient | 3.252 | **3.221** | 3.22 – 3.24 |
| Re = 100, maximum lift coefficient | 0.904 | **1.056** | 0.99 – 1.01 |
| Re = 100, Strouhal number | 0.304 | **0.302** | 0.295 – 0.305 |

Both drag coefficients and the Strouhal number lie inside the reference intervals.
The steady lift, a small difference of large forces, is 2 % below its interval. The
lift amplitude at Re = 100 is the least accurate value, 4.5 % above its interval.

**Finer grid.** `cylinder_re100_stretched.json` has 40 cells per diameter at the cylinder and
larger squares elsewhere, 31,959 cells in all. It gives a maximum drag of 3.230, a maximum
lift of 1.003 and a Strouhal number of 0.302, all inside the intervals. Equal squares of that
size (4.5 times more cells) give 3.226, 1.003 and 0.302. The run needs 48,315 steps
(44 minutes on 8 threads of a busy machine).

![Re = 20: speed and vorticity](cylinder_re20.png)

Re = 20: speed (top) and vorticity (bottom) of the steady flow.

![Re = 100: speed and vorticity](cylinder_re100.png)

Re = 100: vortices of alternating sign drift downstream. (Vorticity is not drawn in
the cells next to the cylinder.)

![Re = 100: drag and lift](cylinder_forces.png)

Re = 100: the oscillation grows out of the slight asymmetry of the geometry and is
periodic from t ≈ 5. Drag oscillates at twice the frequency of the lift, because each
vortex, from either side, raises it once.
