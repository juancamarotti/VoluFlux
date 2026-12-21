#!/usr/bin/env python3
"""Tests of the GUI without a screen (they need a built solver): python3 gui/test_gui.py"""

import copy
import json
import math
import os
import sys
import tempfile
import time
from pathlib import Path

os.environ["QT_QPA_PLATFORM"] = "offscreen"

import numpy as np  # noqa: E402

import case_checks  # noqa: E402
from grid import stretched_lines  # noqa: E402
from main import MainWindow, QtWidgets  # noqa: E402
from snapshot import read_history  # noqa: E402

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"
DEFAULTS = {"compressible_euler": {"reconstruction": "constant", "wall_pressure": "reflected"},
            "incompressible_navier_stokes": {"convection": "upwind", "integrator": "forward_euler",
                                             "preconditioner": "multigrid", "turbulence": "none"}}


def complete(config):
    """The config with the solver's defaults written out."""
    config = copy.deepcopy(config)
    config["solver"] = {**DEFAULTS[config["solver"]["type"]], **config["solver"]}
    config["mesh"].setdefault("merge_threshold", 0.0)
    config.setdefault("geometry", None)
    config["output"]["directory"] = "out"
    config["boundaries"] = {side: {"type": "outflow", "pressure": 0.0} if condition == "outflow" else condition
                            for side, condition in config["boundaries"].items()}
    return config


def wait(app, done, seconds=40):
    end = time.time() + seconds
    while not done():
        assert time.time() < end, "timeout"
        app.processEvents()
        time.sleep(0.005)


def mouse(canvas, axes, action, x, y, button=1):
    """A mouse action at data coordinates."""
    from matplotlib.backend_bases import MouseEvent
    names = {"press": "button_press_event", "move": "motion_notify_event", "release": "button_release_event"}
    px, py = axes.transData.transform((x, y))
    canvas.callbacks.process(names[action], MouseEvent(names[action], canvas, px, py, button))


def drag(canvas, axes, start, end):
    mouse(canvas, axes, "press", *start)
    mouse(canvas, axes, "move", *end)
    mouse(canvas, axes, "release", *end)


def set_channel(case, name, end):
    """A small channel with a circle in it."""
    case.load_file(EXAMPLES / "incompressible/lid_driven_cavity/lid_driven_cavity.json")
    case.grid.nx.setValue(60)
    case.grid.ny.setValue(30)
    case.grid.dx.set(1 / 30)
    case.grid.dy.set(1 / 30)
    case.sides["left"].set({"type": "inflow", "velocity": [1.0, 0.0]})
    case.sides["right"].set("outflow")
    case.sides["top"].set("no_slip_wall")
    case.solid.shape.set("circle")
    case.solid.inputs["circle", "r"].set(0.15)
    case.end.set(end)
    case.write_every.setValue(20)
    case.case_name.setText(name)
    case.update_form()


def test_examples(case):
    """Every example passes through the form unchanged."""
    for i in range(case.start_from.count()):
        path = case.start_from.itemData(i)
        case.load_file(path)
        assert case.config() == complete(json.loads(path.read_text())), path


def test_shapes(case):
    """A shape is remembered, unless the polygon was changed by hand."""
    set_channel(case, "x", 1.0)
    assert case.merge.value() == 0.5  # switched on with the solid
    for shape in ("circle", "rectangle", "airfoil"):
        case.solid.shape.set(shape)
        config = json.loads(json.dumps(case.config()))
        case.solid.shape.set("none")
        case.load(config)
        assert case.solid.shape.value() == shape and case.config() == config
    config["geometry"]["vertices"][0][0] += 0.01
    case.load(config)
    assert case.solid.shape.value() == "polygon" and case.config()["geometry"] == config["geometry"]


def test_sketch(case):
    """Moving the solid and drawing one with the mouse."""
    set_channel(case, "x", 1.0)
    sketch = case.sketch
    sketch.draw()
    drag(sketch, sketch.axes, (0.5, 0.5), (0.75, 0.6))
    case.update_form()
    assert math.isclose(case.solid.inputs["circle", "x"].value(), 0.75, abs_tol=2e-3)
    assert math.isclose(case.solid.inputs["circle", "y"].value(), 0.6, abs_tol=2e-3)
    drag(sketch, sketch.axes, (1.5, 0.2), (1.6, 0.3))  # not on the solid
    assert math.isclose(case.solid.inputs["circle", "x"].value(), 0.75, abs_tol=2e-3)
    case.draw_button.setChecked(True)
    corners = [(0.5, 0.3), (0.9, 0.3), (1.2, 0.9), (0.7, 0.7)]
    for number, corner in enumerate(corners):
        mouse(sketch, sketch.axes, "press", *corner, button=1)
        if number == 2:
            mouse(sketch, sketch.axes, "press", 0, 0, button=3)  # undo, then the right one
            mouse(sketch, sketch.axes, "press", 0.9, 0.6)
        sketch.draw()
    mouse(sketch, sketch.axes, "press", *corners[0])
    expected = [corners[0], corners[1], (0.9, 0.6), corners[3]]
    vertices = case.config()["geometry"]["vertices"]
    assert not case.draw_button.isChecked() and np.allclose(vertices, expected, atol=2e-3), vertices
    drag(sketch, sketch.axes, (0.7, 0.45), (0.8, 0.45))
    assert np.allclose(np.subtract(case.config()["geometry"]["vertices"], vertices), [0.1, 0.0], atol=2e-3)


def test_checks(case):
    """The numbers and warnings of known cases."""
    for name, reynolds in (("cylinder_re100", 100), ("cylinder_re20", 20), ("lid_driven_cavity", 100)):
        case.load_file(next(EXAMPLES.glob(f"*/*/{name}.json")))
        assert math.isclose(case_checks.reynolds_number(case.config()), reynolds, rel_tol=1e-3)
        assert case_checks.warnings(case.config()) == []
    case.load_file(next(EXAMPLES.glob("*/*/cylinder_bow_shock.json")))
    assert math.isclose(case_checks.mach_number(case.config()), 3.0) and case_checks.warnings(case.config()) == []

    def warned(word):
        return any(word in text for text in case_checks.warnings(case.config()))
    set_channel(case, "x", 5.0)
    assert not warned("cannot leave")
    case.sides["right"].set("no_slip_wall")
    assert warned("cannot leave")
    case.sides["left"].set({"type": "inflow", "velocity": [-1.0, 0.0]})
    assert warned("does not point into")
    case.solid.inputs["circle", "x"].set(9.0)
    assert warned("outside the domain")
    case.solid.inputs["circle", "x"].set(0.5)
    case.solid.inputs["circle", "r"].set(0.05)
    assert warned("Fewer than 8 squares")
    case.viscosity.set(1e-6)
    assert warned("finer grid or a lower") or warned("thinner than a square")


def test_run_and_continue(app, window):
    """A stopped and continued run equals an uninterrupted one."""
    answers = []
    window.ask_about_results = lambda name, possible: answers.append(possible) or ("continue" if possible else "cancel")
    set_channel(window.case, "whole", 8.0)
    window.start()
    wait(app, lambda: not window.run.is_running())
    assert window.statusBar().currentMessage().startswith("Finished"), window.run.log.toPlainText()

    window.case.case_name.setText("parts")
    window.start()
    wait(app, lambda: len(window.run.rows) > 5)
    window.run.stop_button.click()
    wait(app, lambda: not window.run.is_running())
    assert window.run.continue_button.isEnabled(), window.run.log.toPlainText()
    stopped_at = len(window.run.rows)
    window.run.continue_button.click()
    wait(app, lambda: not window.run.is_running())
    folders = [window.runs / name for name in ("whole", "parts")]
    whole, parts = (read_history(folder) for folder in folders)
    assert stopped_at < len(whole["time"]) == len(window.run.rows), (stopped_at, len(whole["time"]))
    assert all(np.array_equal(whole[name], parts[name]) for name in whole)

    window.start()  # already at the end time: nothing to continue
    assert answers == [False] and not window.run.is_running()
    window.case.end.set(8.2)
    window.start()
    assert answers == [False, True] and window.run.is_running()
    wait(app, lambda: not window.run.is_running())
    assert math.isclose(read_history(folders[1])["time"][-1], 8.2)
    window.case.grid.nx.setValue(61)
    window.start()
    assert answers == [False, True, False]


def test_stretched_grid(app, window):
    """The suggested grid, and the same grid lines in the form, the solver and the results."""
    case = window.case
    set_channel(case, "stretched", 0.1)
    case.solid.inputs["circle", "x"].set(0.5)
    case.solid.inputs["circle", "y"].set(0.5)
    case.grid.kind.set("stretched")
    case.grid.kind.activated.emit(1)
    mesh = case.config()["mesh"]
    assert mesh["x"]["fine"] == [[0.26, 0.74]] and mesh["y"]["fine"] == [[0, 0], [0.26, 0.74], [1, 1]], mesh
    assert math.isclose(mesh["x"]["to"], 2.0) and mesh["x"]["size"] == case.grid.dx.value()
    case.grid.y.size.set(0.01)
    case.grid.suggest_button.click()  # keeps the sizes
    config = case.config()
    assert config["mesh"]["y"]["size"] == 0.01
    case.load(json.loads(json.dumps(config)))
    assert case.config() == config
    case.grid.y.fine.setText("0, 0.3 to")
    case.update_form()
    assert "Fine places" in case.message.text()
    case.grid.y.fine.setText("0, 0.3 to 5")
    case.update_form()
    assert "outside the domain" in case.message.text()
    case.load(config)

    window.start()
    wait(app, lambda: not window.run.is_running())
    results = window.results
    window.tabs.setCurrentWidget(results)
    results.show_run(window.runs / "stretched")
    results.streamlines.setChecked(True)
    snapshot = results.snapshot
    for lines, axis in zip(snapshot.lines, "xy"):
        assert np.allclose(lines, stretched_lines(config["mesh"][axis]), rtol=0, atol=1e-12)
    centres = np.array([polygon.mean(axis=0) for polygon in snapshot.polygons()])
    regular = np.flatnonzero(snapshot.fields["cell_kind"] == 0)
    assert all(snapshot.cell_at(*centres[i]) == i for i in regular)
    snapshot.fields["velocity"][:, :2] = np.column_stack([-2 * centres[:, 1], 3 * centres[:, 0]])
    assert np.mean(np.abs(snapshot.quantity("vorticity") - 5) < 0.05) > 0.95
    results.streamlines.setChecked(False)


def test_turbulence(app, window):
    """Settings, checks and results of a run with the turbulence model."""
    case = window.case
    set_channel(case, "turbulent", 0.05)
    case.viscosity.set(1e-5)
    case.turbulence.set("spalart_allmaras")
    config = case.config()
    assert config["solver"]["turbulence"] == "spalart_allmaras" and config["solver"]["inflow_turbulence"] == 3
    case.load(json.loads(json.dumps(config)))
    assert case.config() == config
    assert any("y⁺" in text for text in case_checks.warnings(config))
    window.start()
    wait(app, lambda: not window.run.is_running())
    window.tabs.setCurrentWidget(window.results)
    window.results.show_run(window.runs / "turbulent")
    window.results.quantity.setCurrentText("eddy viscosity")
    assert window.results.values.min() >= 0 and window.results.values.max() > 0
    assert "max_y_plus" in read_history(window.runs / "turbulent")


def test_results(app, window, folder):
    """Values, lines, graphs, streamlines and the vorticity of a known field."""
    results = window.results
    window.tabs.setCurrentWidget(results)
    results.show_run(window.runs / "whole")
    for k in range(results.quantity.count()):
        results.quantity.setCurrentIndex(k)
        results.canvas.draw()
    results.streamlines.setChecked(True)
    results.slider.setValue(1)
    results.slider.setValue(results.slider.maximum())
    results.streamlines.setChecked(False)
    assert not results.axes.patches

    snapshot = results.snapshot
    centres = np.array([polygon.mean(axis=0) for polygon in snapshot.polygons()])
    snapshot.fields["velocity"][:, :2] = np.column_stack([-2 * centres[:, 1], 3 * centres[:, 0]])  # vorticity 5
    vorticity = snapshot.quantity("vorticity")
    assert np.mean(np.abs(vorticity - 5) < 0.05) > 0.95
    full = np.flatnonzero(snapshot.fields["cell_kind"] == 0)
    assert all(snapshot.cell_at(*centres[i]) == i for i in full)
    assert snapshot.cell_at(0.5, 0.5) == -1 and snapshot.cell_at(5, 5) == -1

    results.quantity.setCurrentText("velocity y")
    results.canvas.draw()
    drag(results.canvas, results.axes, (0.2, 0.5), (1.8, 0.5))
    _, x, y = results.graph.curves[0]
    outside = np.abs(x + 0.2 - 0.5) > 0.2
    assert np.isnan(y[np.abs(x + 0.2 - 0.5) < 0.1]).all()                       # through the solid
    assert np.allclose(y[outside], 3 * (x[outside] + 0.2), atol=3 / 30)         # v = 3x, within a cell
    mouse(results.canvas, results.axes, "press", 1.0, 0.2)
    mouse(results.canvas, results.axes, "release", 1.0, 0.2)
    shown = float(results.value_label.text().split("=")[1])
    assert abs(shown - 3.0) < 0.06, results.value_label.text()
    mouse(results.canvas, results.axes, "press", 0.5, 0.5)
    mouse(results.canvas, results.axes, "release", 0.5, 0.5)
    assert results.value_label.text().endswith("solid")

    graph = results.graph
    graph.other.setCurrentText("parts")
    assert len(graph.curves) == 2
    graph.kind.set("time")
    graph.column.setCurrentText("drag coefficient")
    history = read_history(window.runs / "whole")
    force = history["pressure_force_x"] + history["viscous_force_x"]
    assert np.allclose(graph.curves[0][2], force / (0.5 * 1.0 * 1.0**2 * 0.3), rtol=1e-3)
    graph.write(folder / "graph.csv")
    assert len((folder / "graph.csv").read_text().splitlines()) == 1 + max(len(c[1]) for c in graph.curves)


def main():
    sys.excepthook = lambda *error: (sys.__excepthook__(*error), os._exit(1))  # also for errors inside Qt
    app = QtWidgets.QApplication([])
    with tempfile.TemporaryDirectory() as folder:
        window = MainWindow(Path(folder) / "runs")
        window.show()
        app.processEvents()
        for test in (test_examples, test_shapes, test_sketch, test_checks):
            test(window.case)
        test_run_and_continue(app, window)
        test_results(app, window, Path(folder))
        test_stretched_grid(app, window)
        test_turbulence(app, window)
        window.close()
    print("GUI tests passed")


if __name__ == "__main__":
    main()
