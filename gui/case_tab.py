"""Case tab: a form for every entry of the JSON config, and a sketch of the case.

config() turns the form into the config, load() does the opposite. The solver
checks the values again and has the last word; its message appears in the Run tab.
"""

import json
import re
from pathlib import Path

from matplotlib.backends.qt_compat import QtCore, QtWidgets

import case_checks
from grid import grid_lines
from grid_editor import GridEditor
from sketch import Sketch
from solid_editor import SolidEditor
from widgets import CaseError, Choice, GasState, Number, Side, Velocity, row

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"
GAS, LIQUID = "compressible_euler", "incompressible_navier_stokes"
SIDES = ("left", "right", "bottom", "top")
INTEGRATORS = {"forward_euler": "Forward Euler (1st order)", "ssp_rk2": "Runge-Kutta 2 (2nd order)"}
CONDITIONS = {
    GAS: {"transmissive": "transmissive (open)", "slip_wall": "slip wall / symmetry",
          "farfield": "far field (supersonic inflow)", "characteristic": "far field (subsonic)"},
    LIQUID: {"no_slip_wall": "wall", "moving_wall": "moving wall", "inflow": "inflow", "outflow": "outflow"},
}
TIPS = {
    "Solver": "Gas with shocks and sound waves, or a liquid / slow air with viscosity.",
    "Flux": "How neighbouring gas states are combined. Rusanov smears shocks more but hardly ever fails.",
    "Reconstruction": "Constant: one value per cell. Linear: a slope in each cell, sharper on the same grid.",
    "Convection": "Upwind: robust but smears vortices. Linear: much sharper, costs about 2-3 times more.",
    "Time integrator": "Runge-Kutta 2 does two stages per step. The linear schemes need it.",
    "Time step: CFL number": "Fraction of the largest stable time step, at most 1. Smaller is safer and slower.",
    "End time": "Simulated time. The flow should cross the domain several times to forget how it started.",
    "Save a picture every": "Time steps between two pictures in the Results tab.",
    "Kinematic viscosity ν": "Speed × length / viscosity is the Reynolds number, which decides how the flow looks.",
    "Heat capacity ratio γ": "1.4 for air.",
    "Grid": "More squares show finer details. Twice as many in x and y takes about 8 times longer.\n"
            "A stretched grid has small squares only where they are needed.",
    "Wall pressure": "Pressure on the solid. The exact one is more accurate, above all with linear reconstruction.",
    "Turbulence model": "None: every vortex must fit on the grid. Spalart-Allmaras: the average effect of turbulence\n"
                        "at high Reynolds number. It needs very small squares at the walls (y⁺ about 1).",
    "Turbulence of the inflow": "Model variable of the entering fluid divided by the viscosity; 3 to 5 is usual.",
    "Pressure solver": "Changes the speed only. Multigrid is much faster on fine grids.",
    "Merge cells smaller than": "Tiny cut cells are joined to a neighbour, so they do not slow down the run.",
    "Type": "Two states: a shock tube, with a jump between the left and the right.",
}
ADVANCED = ("Wall pressure", "Turbulence of the inflow", "Pressure solver", "Merge cells smaller than")


class CaseTab(QtWidgets.QWidget):
    run_requested = QtCore.Signal()

    def __init__(self):
        super().__init__()
        self.loading = False
        self.extra = {}  # solver entries of a loaded file that the form does not show
        self.make_inputs()
        self.place_inputs()
        self.connect_inputs()
        self.start_from.setCurrentIndex(self.start_from.findText("incompressible: lid_driven_cavity"))

    # ---- the form ----------------------------------------------------------------

    def make_inputs(self):
        self.start_from = QtWidgets.QComboBox()
        for path in sorted(EXAMPLES.glob("*/*/*.json")):
            self.start_from.addItem(f"{path.parent.parent.name}: {path.stem}", path)
        self.start_from.setCurrentIndex(-1)
        self.open_button = QtWidgets.QPushButton("Open ...")
        self.save_button = QtWidgets.QPushButton("Save as ...")
        self.case_name = QtWidgets.QLineEdit()
        self.run_button = QtWidgets.QPushButton("Run this case ▶")

        self.solver = Choice({GAS: "Compressible gas (Euler)", LIQUID: "Incompressible (Navier-Stokes)"})
        self.flux = Choice({"rusanov": "Rusanov (robust)", "hllc": "HLLC (sharper)"})
        self.reconstruction = Choice({"constant": "Constant (1st order)", "linear": "Linear (2nd order)"})
        self.wall_pressure = Choice({"reflected": "Reflected state", "exact": "Exact Riemann solution"})
        self.convection = Choice({"upwind": "Upwind (1st order)", "linear": "Linear (2nd order)"})
        self.turbulence = Choice({"none": "None", "spalart_allmaras": "Spalart-Allmaras"})
        self.inflow_turbulence = Number("Turbulence of the inflow", 3.0)
        self.preconditioner = Choice({"multigrid": "Multigrid", "incomplete_cholesky": "Incomplete Cholesky"})
        self.integrator = Choice(INTEGRATORS)
        self.cfl, self.end = Number("CFL number", 0.4), Number("End time", 1.0)

        self.gamma = Number("Gamma", 1.4)
        self.density, self.viscosity = Number("Density", 1.0), Number("Viscosity", 0.01)

        self.write_every = QtWidgets.QSpinBox()
        self.write_every.setRange(1, 10_000_000)
        self.grid = GridEditor()
        self.merge = Number("Merge threshold", 0.5)
        self.solid = SolidEditor()

        self.initial = Choice({"uniform": "Same everywhere", "riemann_x": "Two states, left and right"})
        self.initial_state, self.state_left, self.state_right = (
            GasState("Initial state"), GasState("Left state"), GasState("Right state"))
        self.x_split = Number("Split position", 0.5)
        self.initial_velocity = Velocity("Initial velocity")
        self.sides = {side: Side(side.capitalize()) for side in SIDES}
        self.farfield = GasState("Far-field state")

    def place_inputs(self):
        top = row("Start from", self.start_from, self.open_button, self.save_button, "Name", self.case_name,
                  self.run_button)
        # Each group: title, rows of (label, widget, solver that uses it or None for both).
        groups = [
            ("Numerical method", [
                ("Solver", self.solver, None), ("Flux", self.flux, GAS), ("Reconstruction", self.reconstruction, GAS),
                ("Wall pressure", self.wall_pressure, GAS), ("Convection", self.convection, LIQUID),
                ("Turbulence model", self.turbulence, LIQUID),
                ("Turbulence of the inflow", self.inflow_turbulence, LIQUID),
                ("Pressure solver", self.preconditioner, LIQUID), ("Time integrator", self.integrator, None),
                ("Time step: CFL number", self.cfl, None), ("End time", self.end, None),
                ("Save a picture every", row(self.write_every, "steps"), None)]),
            ("Fluid", [("Heat capacity ratio γ", self.gamma, GAS), ("Density ρ", self.density, LIQUID),
                       ("Kinematic viscosity ν", self.viscosity, LIQUID)]),
            ("Domain and grid", [
                ("Grid", self.grid, None),
                ("Merge cells smaller than", row(self.merge, "of a square"), None)]),
            ("Solid", [(None, self.solid, None)]),
            ("Boundaries", [(side.capitalize(), self.sides[side], None) for side in SIDES]
             + [("Far-field state", self.farfield, GAS)]),
            ("Initial flow", [
                ("Type", self.initial, GAS), ("State", self.initial_state, GAS), ("Split at x", self.x_split, GAS),
                ("Left state", self.state_left, GAS), ("Right state", self.state_right, GAS),
                ("Velocity", self.initial_velocity, LIQUID)]),
        ]
        form = QtWidgets.QVBoxLayout()
        self.advanced = QtWidgets.QCheckBox("Show advanced settings")
        form.addWidget(self.advanced)
        self.rows = {}  # widget -> (label, solver)
        for title, entries in groups:
            box = QtWidgets.QGroupBox(title)
            layout = QtWidgets.QFormLayout(box)
            for text, widget, solver in entries:
                if text is None:
                    layout.addRow(widget)
                    continue
                label = QtWidgets.QLabel(text)
                layout.addRow(label, widget)
                for part in (label, widget):
                    part.setToolTip(TIPS.get(text, ""))
                self.rows[widget] = (label, solver)
            form.addWidget(box)
        form.addStretch()
        inner = QtWidgets.QWidget()
        inner.setLayout(form)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(inner)

        self.sketch = Sketch()
        self.draw_button = QtWidgets.QPushButton("Draw the solid")
        self.draw_button.setCheckable(True)
        self.message = QtWidgets.QLabel()
        self.message.setWordWrap(True)
        right = QtWidgets.QWidget()
        side = QtWidgets.QVBoxLayout(right)
        side.addWidget(row(self.draw_button, "or drag the solid to move it"))
        side.addWidget(self.sketch, stretch=1)
        side.addWidget(self.message)
        splitter = QtWidgets.QSplitter()
        splitter.addWidget(scroll)
        splitter.addWidget(right)
        splitter.setSizes([560, 590])
        page = QtWidgets.QVBoxLayout(self)
        page.addWidget(top)
        page.addWidget(splitter, stretch=1)

    def connect_inputs(self):
        self.start_from.currentIndexChanged.connect(lambda _: self.load_file(self.start_from.currentData()))
        self.open_button.clicked.connect(self.open)
        self.save_button.clicked.connect(self.save)
        self.run_button.clicked.connect(self.run_requested)
        self.solver.changed.connect(self.solver_changed)
        # Any change redraws the sketch, at most once every 200 ms.
        self.redraw = QtCore.QTimer(self)
        self.redraw.setSingleShot(True)
        self.redraw.setInterval(200)
        self.redraw.timeout.connect(self.update_form)
        for widget in self.findChildren(QtWidgets.QLineEdit):
            widget.textChanged.connect(lambda *_: self.redraw.start())
        for widget in self.findChildren(QtWidgets.QSpinBox):
            widget.valueChanged.connect(lambda *_: self.redraw.start())  # start(value) would change the delay
        for widget in self.findChildren(Choice):
            widget.changed.connect(self.redraw.start)
        self.solid.changed.connect(self.redraw.start)
        self.solid.shape.changed.connect(self.shape_chosen)
        self.grid.suggestion_wanted.connect(self.suggest_grid)
        self.advanced.toggled.connect(self.update_form)
        self.draw_button.toggled.connect(self.draw_polygon)
        self.sketch.solid_moved.connect(self.solid.move)
        self.sketch.polygon_drawn.connect(self.polygon_drawn)
        self.solver_changed()

    def solver_changed(self):
        """The two solvers have different boundary conditions."""
        for side in self.sides.values():
            side.kind.set_options(CONDITIONS[self.solver.value()])
        self.update_form()

    def second_order(self):
        scheme = self.reconstruction if self.solver.value() == GAS else self.convection
        return scheme.value() == "linear"

    def update_form(self, *_):
        """Show the inputs that matter now, then the sketch."""
        solver = self.solver.value()
        two_states = self.initial.value() == "riemann_x"
        needs_farfield = any(s.kind.value() in ("farfield", "characteristic") for s in self.sides.values())
        hidden = {self.farfield: not needs_farfield, self.initial_state: two_states, self.x_split: not two_states,
                  self.inflow_turbulence: self.turbulence.value() == "none",
                  self.state_left: not two_states, self.state_right: not two_states}
        for widget, (label, only) in self.rows.items():
            visible = only in (None, solver) and not hidden.get(widget, False)
            visible = visible and (self.advanced.isChecked() or label.text() not in ADVANCED)
            label.setVisible(visible)
            widget.setVisible(visible)
        self.grid.show_inputs(self.advanced.isChecked())
        # The linear schemes are unstable with forward Euler; the solver rejects that pair.
        if self.second_order():
            self.integrator.set("ssp_rk2")
        self.integrator.setEnabled(not self.second_order())
        self.draw()

    # ---- form <-> config -----------------------------------------------------------

    def name(self):
        name = self.case_name.text().strip()
        if not re.fullmatch(r"[\w-]+", name):
            raise CaseError("Name: use letters, digits, - and _ only")
        return name

    def config(self):
        """The config described by the form. Raises CaseError for a bad entry."""
        solver = {"type": self.solver.value(), **self.extra}
        config = {"schema_version": 1, "application": "fluid_dynamics", "solver": solver,
                  "mesh": {**self.grid.value(), "merge_threshold": self.merge.value()},
                  "geometry": self.solid.value()}
        boundaries = {side: widget.value() for side, widget in self.sides.items()}
        if solver["type"] == GAS:
            solver.update(flux=self.flux.value(), reconstruction=self.reconstruction.value(),
                          wall_pressure=self.wall_pressure.value())
            config["gas"] = {"gamma": self.gamma.value()}
            if self.initial.value() == "uniform":
                config["initial"] = {"type": "uniform", **self.initial_state.value()}
            else:
                config["initial"] = {"type": "riemann_x", "x_split": self.x_split.value(),
                                     "left": self.state_left.value(), "right": self.state_right.value()}
            if "farfield" in boundaries.values() or "characteristic" in boundaries.values():
                boundaries["farfield"] = self.farfield.value()
        else:
            solver.update(density=self.density.value(), viscosity=self.viscosity.value(),
                          convection=self.convection.value(), preconditioner=self.preconditioner.value(),
                          turbulence=self.turbulence.value())
            if self.turbulence.value() != "none":
                solver["inflow_turbulence"] = self.inflow_turbulence.value()
            config["initial"] = {"type": "uniform", "velocity": self.initial_velocity.value()}
        solver["integrator"] = "ssp_rk2" if self.second_order() else self.integrator.value()
        config["boundaries"] = boundaries
        config["time"] = {"end": self.end.value(), "cfl": self.cfl.value()}
        config["output"] = {"directory": "out", "write_every": self.write_every.value()}
        if self.solid.describe():
            config["editor"] = {"solid": self.solid.describe()}  # ignored by the solver
        return config

    def load(self, config):
        """Fill the form from a config. Missing entries get the solver's defaults."""
        self.loading = True
        try:
            self.fill(config)
        finally:
            self.loading = False
        self.update_form()

    def fill(self, config):
        solver, mesh, initial = dict(config["solver"]), config["mesh"], config["initial"]
        self.solver.set(solver.pop("type"))
        self.integrator.set(solver.pop("integrator", "forward_euler"))
        if self.solver.value() == GAS:
            self.flux.set(solver.pop("flux"))
            self.reconstruction.set(solver.pop("reconstruction", "constant"))
            self.wall_pressure.set(solver.pop("wall_pressure", "reflected"))
            self.gamma.set(config.get("gas", {}).get("gamma", 1.4))
            self.initial.set(initial["type"])
            if initial["type"] == "uniform":
                self.initial_state.set(initial)
            else:
                self.x_split.set(initial["x_split"])
                self.state_left.set(initial["left"])
                self.state_right.set(initial["right"])
            if "farfield" in config["boundaries"]:
                self.farfield.set(config["boundaries"]["farfield"])
        else:
            self.density.set(solver.pop("density"))
            self.viscosity.set(solver.pop("viscosity"))
            self.convection.set(solver.pop("convection", "upwind"))
            self.preconditioner.set(solver.pop("preconditioner", "multigrid"))
            self.turbulence.set(solver.pop("turbulence", "none"))
            self.inflow_turbulence.set(solver.pop("inflow_turbulence", 3.0))
            self.initial_velocity.set(initial["velocity"])
        self.extra = solver  # what is left, for example pressure_tolerance
        for side, widget in self.sides.items():
            widget.set(config["boundaries"][side])
        self.grid.set(mesh)
        for number, value in ((self.merge, mesh.get("merge_threshold", 0.0)), (self.end, config["time"]["end"]), (self.cfl, config["time"].get("cfl", 0.4))):
            number.set(value)
        self.write_every.setValue(config["output"]["write_every"])
        self.solid.set(config.get("geometry"), config.get("editor", {}).get("solid"))

    def load_file(self, path):
        if path is None:
            return
        path = Path(path)
        try:
            self.load(json.loads(path.read_text()))
        except (OSError, ValueError, KeyError, TypeError) as error:
            self.message.setText(f"Could not open {path.name}: {type(error).__name__} {error}")
            return
        self.case_name.setText(path.parent.name if path.stem == "case" else path.stem)

    def open(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open a case", str(EXAMPLES), "Cases (*.json)")
        if path:
            self.load_file(path)

    def save(self):
        try:
            text = json.dumps(self.config(), indent=2) + "\n"
        except CaseError as error:
            self.message.setText(str(error))
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save the case", f"{self.case_name.text()}.json",
                                                        "Cases (*.json)")
        if path:
            Path(path).write_text(text)

    # ---- sketch and checks ---------------------------------------------------------------

    def draw(self):
        """The sketch, the facts and the warnings of the current form."""
        try:
            config = self.config()
        except CaseError as error:
            self.message.setText(f"⚠ {error}")
            return
        mesh = config["mesh"]
        positive = [*((mesh[key], key) for key in ("dx", "dy") if key in mesh), (config["time"]["end"], "end time"),
                    (config["time"]["cfl"], "CFL number")]
        wrong = [name for value, name in positive if value <= 0]
        if wrong:
            self.message.setText(f"⚠ {wrong[0]} must be positive")
            return
        try:
            grid_lines(mesh)
        except ValueError as error:
            self.message.setText(f"⚠ Grid: {error}")
            return
        self.sketch.show_case(config, {side: (w.kind.value(), w.kind.currentText()) for side, w in self.sides.items()})
        self.message.setText("\n".join([*case_checks.facts(config), *(f"⚠ {w}" for w in case_checks.warnings(config))]))

    def draw_polygon(self, on):
        self.draw_button.setText("Cancel drawing" if on else "Draw the solid")
        if on:
            self.message.setText("Click the corners in the sketch. Click the first corner again to finish, "
                                 "right-click to undo.")
        if on != (self.sketch.corners is not None):
            self.sketch.set_drawing(on)
            if not on:
                self.draw()

    def suggest_grid(self):
        """Small squares at the solid and, for viscous flow, at the walls."""
        try:
            geometry = self.solid.value()
            walls = [side for side, w in self.sides.items() if w.kind.value() in ("no_slip_wall", "moving_wall")]
            self.grid.suggest(case_checks.solid_box({"geometry": geometry}), walls,
                              coming_from_equal=self.grid.stretched.isHidden())
        except CaseError as error:
            self.message.setText(f"⚠ {error}")
            return
        self.update_form()

    def polygon_drawn(self, corners):
        self.solid.set_points(corners)
        self.draw_button.setChecked(False)
        self.update_form()

    def shape_chosen(self):
        """A solid needs cell merging, or tiny cut cells make the time step tiny."""
        if not self.loading and self.solid.shape.value() != "none" and self.merge.text() == "0":
            self.merge.set(0.5)
