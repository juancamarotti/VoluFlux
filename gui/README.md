# VoluFlux GUI

[Back to the README](../README.md)

Set up a case, run it and look at the flow, without editing JSON.

```sh
python3 gui/main.py
```

Needs a built solver (`build-rel/` or `build/`), Python 3 with matplotlib ≥ 3.6 and PyQt5
(Ubuntu: `python3-pyqt5 python3-matplotlib`). Over SSH, connect with `ssh -Y`; a Mac also
needs [XQuartz](https://www.xquartz.org).

| Tab | What it does |
|---|---|
| 1. Case | Solver, flux, order, turbulence model, time integrator, CFL number, fluid, grid (equal or stretched), solid, boundaries and initial flow, with a sketch. Drag the solid to move it, or draw one by clicking its corners. Below the sketch: Reynolds or Mach number, resolution, expected steps and warnings |
| 2. Run | Live plot of `diagnostics.csv`, progress, time left, solver messages. Stop saves the state; Continue goes on from it |
| 3. Results | Speed, pressure, Mach number, vorticity and more through time, streamlines. Click: value at a point. Drag: graph along that line. Graphs over time include drag and lift coefficients; two runs can be compared, and the data saved as CSV |

Each case is stored in `gui/out/<name>/`: `case.json`, `diagnostics.csv` and the snapshots
(`run.pvd` opens in ParaView). The time step follows from the CFL number; the solver has no
fixed time step.

## How it works

The GUI only writes and reads files; it never calls the solver code.

| File | Content |
|---|---|
| `main.py` | The window; connects the three tabs |
| `case_tab.py`, `solid_editor.py`, `widgets.py` | The form: `load()` config → form, `config()` form → config |
| `grid_editor.py`, `grid.py` | Equal or stretched grid; the same grid lines as in the solver |
| `sketch.py` | The drawing of the case; moving and drawing the solid |
| `case_checks.py` | Reynolds and Mach number, resolution, warnings |
| `run_tab.py` | Starts the solver in the background and follows its output |
| `results_tab.py`, `graph_panel.py` | The picture and the graph below it |
| `snapshot.py` | Reads the output; vorticity, value at a point, values along a line |
| `test_gui.py` | Test without a screen: `python3 gui/test_gui.py` |

The solid's shape (for example "circle, radius 0.1") is stored in the case under `"editor"`,
which the solver ignores. The warnings and step estimates are rules of thumb, not guarantees.

A coefficient is force / (½ ρ U² L). The GUI suggests U and L from the case (mean inflow speed,
longer side of the solid, i.e. the diameter or chord); check them before comparing with published values.

Vorticity is computed from differences between neighbouring grid squares: good for pictures,
not for precise values in the cells at the solid.
