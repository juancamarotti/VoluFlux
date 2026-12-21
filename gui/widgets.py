"""Small input widgets used by the case editor."""

import math

from matplotlib.backends.qt_compat import QtCore, QtWidgets


class CaseError(Exception):
    """The form holds something that is not a valid case."""


def text_of(number):
    """Short text that gives back exactly the same number."""
    short = f"{number:.12g}"
    return short if float(short) == number else repr(float(number))


class Number(QtWidgets.QLineEdit):
    """Text field for one number (1e-3 is allowed)."""

    def __init__(self, name, value=0.0):
        super().__init__()
        self.name = name
        self.setMinimumWidth(60)
        self.set(value)

    def set(self, value):
        self.setText(text_of(value))

    def value(self):
        try:
            number = float(self.text())
        except ValueError:
            number = math.nan
        if not math.isfinite(number):
            raise CaseError(f"{self.name}: '{self.text()}' is not a number")
        return number


class Choice(QtWidgets.QComboBox):
    """Drop-down list: shows a description, returns the word used in the config."""

    changed = QtCore.Signal()

    def __init__(self, options):
        super().__init__()
        self.set_options(options)
        self.currentIndexChanged.connect(lambda _: self.changed.emit())

    def set_options(self, options):
        self.clear()
        for word, description in options.items():
            self.addItem(description, word)

    def set(self, word):
        self.setCurrentIndex(self.findData(word))

    def value(self):
        return self.currentData()


def row(*widgets):
    """Widgets side by side; a string becomes a label."""
    box = QtWidgets.QWidget()
    layout = QtWidgets.QHBoxLayout(box)
    layout.setContentsMargins(0, 0, 0, 0)
    for widget in widgets:
        if isinstance(widget, str):
            layout.addWidget(QtWidgets.QLabel(widget))
        else:
            layout.addWidget(widget, stretch=1)
    return box


class Velocity(QtWidgets.QWidget):
    """Two numbers u, v."""

    def __init__(self, name):
        super().__init__()
        self.u, self.v = Number(f"{name}, u"), Number(f"{name}, v")
        layout = QtWidgets.QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(row("u", self.u, "v", self.v))

    def set(self, velocity):
        self.u.set(velocity[0])
        self.v.set(velocity[1])

    def value(self):
        return [self.u.value(), self.v.value()]


class GasState(QtWidgets.QWidget):
    """Density, velocity and pressure of a gas."""

    def __init__(self, name):
        super().__init__()
        self.rho, self.pressure = Number(f"{name}, density", 1.0), Number(f"{name}, pressure", 1.0)
        self.velocity = Velocity(name)
        layout = QtWidgets.QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(row("ρ", self.rho, self.velocity, "p", self.pressure))

    def set(self, state):
        self.rho.set(state["rho"])
        self.velocity.set(state["velocity"])
        self.pressure.set(state["pressure"])

    def value(self):
        return {"rho": self.rho.value(), "velocity": self.velocity.value(), "pressure": self.pressure.value()}


class Side(QtWidgets.QWidget):
    """Boundary condition of one side of the domain, with the inputs it needs."""

    def __init__(self, name):
        super().__init__()
        self.kind = Choice({})
        self.velocity = Velocity(f"{name} boundary")
        self.profile = Choice({"uniform": "uniform", "parabolic": "parabola (peak = u, v)"})
        self.pressure = Number(f"{name} boundary, pressure")
        self.pressure_row = row("p", self.pressure)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        for widget in (self.kind, self.velocity, self.profile, self.pressure_row):
            layout.addWidget(widget)
        self.kind.changed.connect(self.show_inputs)

    def show_inputs(self):
        kind = self.kind.value()
        self.velocity.setVisible(kind in ("moving_wall", "inflow"))
        self.profile.setVisible(kind == "inflow")
        self.pressure_row.setVisible(kind == "outflow")

    def set(self, condition):
        if isinstance(condition, str):
            condition = {"type": condition}
        self.kind.set(condition["type"])
        self.velocity.set(condition.get("velocity", [0.0, 0.0]))
        self.profile.set(condition.get("profile", "uniform"))
        self.pressure.set(condition.get("pressure", 0.0))

    def value(self):
        kind = self.kind.value()
        if kind == "moving_wall":
            return {"type": kind, "velocity": self.velocity.value()}
        if kind == "inflow":
            return {"type": kind, "profile": self.profile.value(), "velocity": self.velocity.value()}
        if kind == "outflow":
            return {"type": kind, "pressure": self.pressure.value()}
        return kind
