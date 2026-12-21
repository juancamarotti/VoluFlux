"""Choice of the solid: none, a simple shape, an airfoil or any polygon."""

import math
import sys
from pathlib import Path

from matplotlib.backends.qt_compat import QtCore, QtWidgets

from widgets import CaseError, Choice, Number, text_of

sys.path.append(str(Path(__file__).resolve().parent.parent / "tools"))
from naca_airfoil import naca4  # noqa: E402

CIRCLE_POINTS = 128
AIRFOIL_CUT = 0.9  # the thin trailing edge is cut off, see tools/naca_airfoil.py

# Shape -> its inputs: (key, label, first value).
SHAPES = {
    "none": [],
    "circle": [("x", "Centre x", 0.5), ("y", "Centre y", 0.5), ("r", "Radius", 0.1)],
    "rectangle": [("x", "Left", 0.4), ("y", "Bottom", 0.4), ("w", "Width", 0.2), ("h", "Height", 0.2)],
    "airfoil": [("x", "Leading edge x", 0.3), ("y", "Leading edge y", 0.5), ("chord", "Chord", 0.4),
                ("angle", "Angle of attack (°)", 5.0)],
    "polygon": [],
}


class SolidEditor(QtWidgets.QWidget):
    changed = QtCore.Signal()

    def __init__(self):
        super().__init__()
        self.shape = Choice({"none": "none", "circle": "circle", "rectangle": "rectangle",
                             "airfoil": "NACA airfoil", "polygon": "polygon (list of points)"})
        form = QtWidgets.QFormLayout(self)
        form.setContentsMargins(0, 0, 0, 0)
        form.addRow("Shape", self.shape)
        self.inputs, self.rows = {}, []  # rows: (shape, label, widget)
        for shape, fields in SHAPES.items():
            for key, label, value in fields:
                number = Number(f"Solid, {label.lower()}", value)
                number.textChanged.connect(self.changed)
                self.inputs[shape, key] = number
                self.add_row(form, shape, label, number)
        self.digits = QtWidgets.QLineEdit("0012")
        self.digits.textChanged.connect(self.changed)
        self.add_row(form, "airfoil", "NACA digits", self.digits)
        self.points = QtWidgets.QPlainTextEdit()
        self.points.setPlaceholderText("one point per line:  x  y")
        self.points.setMaximumHeight(120)
        self.points.textChanged.connect(self.changed)
        self.add_row(form, "polygon", "Points", self.points)
        self.shape.changed.connect(self.show_inputs)
        self.show_inputs()

    def add_row(self, form, shape, label, widget):
        label = QtWidgets.QLabel(label)
        form.addRow(label, widget)
        self.rows.append((shape, label, widget))

    def show_inputs(self):
        for shape, label, widget in self.rows:
            label.setVisible(shape == self.shape.value())
            widget.setVisible(shape == self.shape.value())
        self.changed.emit()

    def set(self, geometry, description=None):
        """Show the solid of a config. The solver only knows polygons; `description`
        (see describe()) brings back the shape if it still gives the same polygon."""
        if description and description.get("shape") in ("circle", "rectangle", "airfoil"):
            shape = description["shape"]
            self.shape.set(shape)
            for key, _, _ in SHAPES[shape]:
                self.inputs[shape, key].set(description[key])
            self.digits.setText(description.get("digits", "0012"))
            if self.value() == geometry:
                return
        if geometry:
            self.set_points(geometry["vertices"])
        self.shape.set("polygon" if geometry else "none")

    def set_points(self, vertices):
        self.points.setPlainText("\n".join(f"{text_of(x)} {text_of(y)}" for x, y in vertices))
        self.shape.set("polygon")

    def describe(self):
        """The shape and its inputs, or None for a polygon or no solid."""
        shape = self.shape.value()
        if not SHAPES[shape]:
            return None
        description = {"shape": shape, **{key: self.inputs[shape, key].value() for key, _, _ in SHAPES[shape]}}
        if shape == "airfoil":
            description["digits"] = self.digits.text().strip()
        return description

    def move(self, dx, dy):
        shape = self.shape.value()
        if shape == "polygon":
            self.set_points([[round(x + dx, 12), round(y + dy, 12)] for x, y in self.polygon_points()])
            return
        for key, distance in (("x", dx), ("y", dy)):
            number = self.inputs[shape, key]
            number.set(round(number.value() + distance, 12))

    def value(self):
        """The `geometry` entry of the config."""
        shape = self.shape.value()
        if shape == "none":
            return None
        if shape == "polygon":
            vertices = self.polygon_points()
        else:
            value = {key: self.inputs[shape, key].value() for key, _, _ in SHAPES[shape]}
            vertices = getattr(self, shape)(**value)
        return {"type": "polygon", "vertices": vertices}

    def circle(self, x, y, r):
        self.require_positive(r, "radius")
        angles = [2 * math.pi * (k + 0.37) / CIRCLE_POINTS for k in range(CIRCLE_POINTS)]
        return [[round(x + r * math.cos(a), 12), round(y + r * math.sin(a), 12)] for a in angles]

    def rectangle(self, x, y, w, h):
        self.require_positive(min(w, h), "width and height")
        return [[x, y], [x + w, y], [x + w, y + h], [x, y + h]]

    def airfoil(self, x, y, chord, angle):
        self.require_positive(chord, "chord")
        try:
            return naca4(self.digits.text().strip(), chord, AIRFOIL_CUT, 60, (x, y), angle)
        except ValueError:
            raise CaseError("Solid: the NACA code needs four digits, for example 0012 or 2412") from None

    def polygon_points(self):
        vertices = []
        for number, line in enumerate(self.points.toPlainText().splitlines(), start=1):
            if not line.strip():
                continue
            try:
                x, y = (float(word) for word in line.replace(",", " ").split())
            except ValueError:
                raise CaseError(f"Solid, point line {number}: expected two numbers, got '{line}'") from None
            vertices.append([x, y])
        if len(vertices) < 3:
            raise CaseError("Solid: a polygon needs at least three points")
        return vertices

    @staticmethod
    def require_positive(value, name):
        if value <= 0:
            raise CaseError(f"Solid: {name} must be positive")
