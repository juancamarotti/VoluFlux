"""Curves below the picture: values along a line, or the history of a run; two runs can be compared."""

import json

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.backends.qt_compat import QtCore, QtWidgets
from matplotlib.figure import Figure

import case_checks
from snapshot import list_snapshots, read_history
from widgets import CaseError, Choice, Number, row

COEFFICIENTS = {"drag coefficient": "x", "lift coefficient": "y"}


def read_case(folder):
    """case.json of a run made with this GUI, or None."""
    try:
        return json.loads((folder / "case.json").read_text())
    except (OSError, ValueError):
        return None


class GraphPanel(QtWidgets.QWidget):
    def __init__(self, read_snapshot):
        super().__init__()
        self.read_snapshot = read_snapshot  # path -> Snapshot (kept in memory by the Results tab)
        self.curves = []                    # (label, x, y) as drawn
        self.x_label = self.y_label = ""
        self.kind = Choice({"line": "along the line", "time": "over time"})
        self.column = QtWidgets.QComboBox()
        self.other = QtWidgets.QComboBox()
        self.speed, self.length = Number("Reference speed", 1.0), Number("Reference length", 1.0)
        self.density = Number("Reference density", 1.0)
        self.references = row("ρ", self.density, "U", self.speed, "L", self.length)
        self.references.setToolTip("Coefficient = force / (½ ρ U² L)")
        self.save_button = QtWidgets.QPushButton("Save data ...")
        self.note = QtWidgets.QLabel()
        self.canvas = FigureCanvasQTAgg(Figure(layout="constrained"))
        self.canvas.setMinimumHeight(120)  # matplotlib fails without any height
        self.axes = self.canvas.figure.add_subplot()
        page = QtWidgets.QVBoxLayout(self)
        page.setContentsMargins(0, 0, 0, 0)
        page.addWidget(row("Graph", self.kind, self.column, self.references, "Compare with", self.other,
                           self.save_button))
        page.addWidget(self.canvas, stretch=1)
        page.addWidget(self.note)
        self.save_button.clicked.connect(self.save)
        self.state = None
        for signal in (self.kind.currentIndexChanged, self.column.currentIndexChanged, self.other.currentIndexChanged):
            signal.connect(lambda _: self.draw())
        self.typing = QtCore.QTimer(self)  # draw when typing pauses
        self.typing.setSingleShot(True)
        self.typing.setInterval(300)
        self.typing.timeout.connect(self.draw)
        for number in (self.speed, self.length, self.density):
            number.textChanged.connect(lambda _: self.typing.start())

    def set_runs(self, runs):
        """Offer the runs {label: folder} for comparison."""
        chosen = self.other.currentText()
        self.other.blockSignals(True)
        self.other.clear()
        self.other.addItem("nothing", None)
        for label, folder in runs.items():
            self.other.addItem(label, folder)
        self.other.setCurrentIndex(max(self.other.findText(chosen), 0))
        self.other.blockSignals(False)

    def set_run(self, folder):
        """A new run: fill in the reference values of its case."""
        case = read_case(folder)
        if case:
            for number, value in zip((self.density, self.speed, self.length), case_checks.reference(case)):
                number.set(float(f"{value:.4g}"))

    def show_state(self, folder, label, time, quantity, line):
        """What the picture shows now."""
        self.state = (folder, label, time, quantity, line)
        self.draw()

    def draw(self):
        if self.state is None or not self.isVisible():
            return
        folder, label, time, quantity, line = self.state
        history = self.kind.value() == "time"
        self.column.setVisible(history)
        runs = [(label, folder)]
        if self.other.currentData() is not None and self.other.currentData() != folder:
            runs.append((self.other.currentText(), self.other.currentData()))
        self.curves, problems = [], []
        for name, run in runs:
            try:
                self.curves.append((name, *(self.over_time(run) if history else self.on_line(run, time, quantity, line))))
            except (CaseError, OSError, KeyError) as error:
                problems.append(f"{name}: {error}")
        self.references.setVisible(history and self.column.currentText() in COEFFICIENTS)
        self.x_label = "time" if history else "distance along the line"
        self.y_label = self.column.currentText() if history else quantity
        self.axes.clear()
        for name, x, y in self.curves:
            step = len(x) // 3000 + 1
            self.axes.plot(x[::step], y[::step], label=name)
        self.axes.set_xlabel(self.x_label)
        self.axes.set_ylabel(self.y_label)
        self.axes.grid(alpha=0.3)
        if len(self.curves) > 1:
            self.axes.legend()
        if history and self.curves:
            self.scale(problems)
        self.note.setText("; ".join(problems))
        self.canvas.draw_idle()

    def scale(self, problems):
        """The start of a run has a force peak that would flatten the rest: fit the axis to the later part."""
        late = np.concatenate([y[len(y) // 10:] for _, _, y in self.curves])
        late = late[np.isfinite(late)]
        if late.size and late.max() > late.min():
            margin = 0.08 * (late.max() - late.min())
            low, high = self.axes.get_ylim()
            if high - low > 3 * (late.max() - late.min()):
                self.axes.set_ylim(late.min() - margin, late.max() + margin)
                problems.append("peak at the start not shown in full")
        name, _, y = self.curves[0]
        last = y[-(len(y) // 4 or 1):]
        problems.append(f"{name}, last quarter: {last.min():.4g} to {last.max():.4g}, mean {last.mean():.4g}")

    def on_line(self, folder, time, quantity, line):
        snapshots = list_snapshots(folder)
        if not snapshots:
            raise CaseError("no pictures")
        _, path = min(snapshots, key=lambda s: abs(s[0] - time))
        snapshot = self.read_snapshot(path)
        if quantity not in snapshot.quantities():
            raise CaseError(f"has no {quantity}")
        gamma = (read_case(folder) or {}).get("gas", {}).get("gamma", 1.4)
        return snapshot.along_line(snapshot.quantity(quantity, gamma), *line)

    def over_time(self, folder):
        history = read_history(folder)
        if not history:
            raise CaseError("no history")
        if folder == self.state[0]:
            self.fill_columns(history)
        name = self.column.currentText()
        if name in COEFFICIENTS:
            return history["time"], self.coefficient(history, COEFFICIENTS[name])
        if name not in history:
            raise CaseError(f"has no {name}")
        return history["time"], history[name]

    def fill_columns(self, history):
        names = [*COEFFICIENTS, *(name for name in history if name not in ("step", "time"))]
        if names != [self.column.itemText(k) for k in range(self.column.count())]:
            self.column.blockSignals(True)
            self.column.clear()
            self.column.addItems(names)
            self.column.blockSignals(False)

    def coefficient(self, history, axis):
        parts = [name for name in (f"force_{axis}", f"pressure_force_{axis}", f"viscous_force_{axis}") if name in history]
        scale = 0.5 * self.density.value() * self.speed.value() ** 2 * self.length.value()
        if scale <= 0:
            raise CaseError("ρ, U and L must be positive for a coefficient")
        return sum(history[name] for name in parts) / scale

    def save(self):
        """The drawn curves as a CSV file: one x and one y column per run."""
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save data", "graph.csv", "CSV (*.csv)")
        if path:
            self.write(path)

    def write(self, path):
        header = ",".join(f"{name}: {self.x_label},{name}: {self.y_label}" for name, _, _ in self.curves)
        length = max((len(x) for _, x, _ in self.curves), default=0)
        table = np.full((length, 2 * len(self.curves)), np.nan)
        for k, (_, x, y) in enumerate(self.curves):
            table[:len(x), 2 * k], table[:len(y), 2 * k + 1] = x, y
        np.savetxt(path, table, delimiter=",", header=header, comments="", fmt="%.10g")
