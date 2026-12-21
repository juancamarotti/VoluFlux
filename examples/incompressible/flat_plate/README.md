# Turbulent flow along a flat plate

[Back to the README](../../../README.md)

Air or water flows along a smooth plate. Friction slows the fluid at the wall, and at
high Reynolds number this thin layer is turbulent. The eddies are far too small for the
grid, so the Spalart–Allmaras model adds their average effect as an extra viscosity.
The friction and the velocity profile of this flow are well known, which makes it the
standard test of a turbulence model.

## Setup

| | |
|---|---|
| Domain | 1.1 × 0.3, the plate is the bottom side |
| Fluid | U = 1, ρ = 1, ν = 2·10⁻⁷: Re = 5·10⁶ at x = 1 |
| Grid | stretched, 50 × 61 squares; 10⁻⁵ high at the plate, 0.03 far away |
| Scheme | second order, `spalart_allmaras`, CFL 0.8 |
| Boundaries | left: `inflow`; right and top: `outflow`; bottom: `no_slip_wall` |

Equal squares as small as those at the plate would need about 5,500 times more of them.

## Run

```sh
./build-rel/cfd_playground run examples/incompressible/flat_plate/flat_plate.json --threads 4
python3 tools/plot_flat_plate.py
```

The run took 6.6 minutes on a busy machine (43,206 steps).

## Result

Friction coefficient c_f = τ_w / (½ρU²), compared with the Kármán–Schoenherr correlation
at the computed momentum thickness:

| x | Re_x | first cell y⁺ | c_f | Correlation | Difference |
|---|---|---|---|---|---|
| 0.20 | 1.00·10⁶ | 1.05 | 0.00353 | 0.00365 | −3.1 % |
| 0.50 | 2.50·10⁶ | 0.98 | 0.00305 | 0.00309 | −1.3 % |
| 0.97 | 4.85·10⁶ | 0.93 | 0.00276 | 0.00277 | −0.4 % |

A coarser grid (32 × 35, first cell at y⁺ ≈ 2) gives 0.00282 at x = 0.97.

![Friction and velocity profile](flat_plate.png)

Left: friction along the plate. Right: velocity at x = 0.97 in wall units. It follows
u⁺ = y⁺ next to the wall and the log law further out; the last points are the free stream.
