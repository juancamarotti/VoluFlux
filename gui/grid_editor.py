"""Inputs for the domain and the grid: equal squares, or small ones only where they are needed."""

from matplotlib.backends.qt_compat import QtCore, QtWidgets

from grid import is_stretched
from widgets import CaseError, Choice, Number, row, text_of

FINE_TIP = ("Places with small squares: 'begin to end', or one coordinate for a wall; separate them with commas.\n"
            "Example: 0, 0.15 to 0.35")


class FinePlaces(QtWidgets.QLineEdit):
    """Text like '0, 0.15 to 0.35' for [[0, 0], [0.15, 0.35]]."""

    def set(self, places):
        self.setText(", ".join(text_of(a) if a == b else f"{text_of(a)} to {text_of(b)}" for a, b in places))

    def value(self):
        places = []
        for part in filter(None, (p.strip() for p in self.text().split(","))):
            try:
                ends = [float(word) for word in part.split("to")]
            except ValueError:
                ends = []
            if len(ends) not in (1, 2):
                raise CaseError(f"Fine places: '{part}' is not a number or 'begin to end'")
            places.append([ends[0], ends[-1]])
        return places


class Axis(QtWidgets.QWidget):
    """One direction of a stretched grid."""

    def __init__(self, name):
        super().__init__()
        self.start, self.end = Number(f"{name} from"), Number(f"{name} to", 1.0)
        self.size, self.largest = Number(f"Smallest square in {name}", 0.01), Number(f"Largest square in {name}", 0.05)
        self.growth, self.fine = Number(f"Growth in {name}", 1.1), FinePlaces()
        self.growth.setToolTip("Largest ratio of two neighbouring squares: 1.05 to 1.2 is usual, smaller is more accurate.")
        self.fine.setToolTip(FINE_TIP)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(row(f"{name} from", self.start, "to", self.end, "growth", self.growth))
        layout.addWidget(row("square from", self.size, "to", self.largest))
        layout.addWidget(row("fine at", self.fine))

    def set(self, axis):
        self.start.set(axis["from"])
        self.end.set(axis["to"])
        self.size.set(axis["size"])
        self.largest.set(axis.get("max_size", axis["size"]))
        self.growth.set(axis.get("growth", 1.1))
        self.fine.set(axis.get("fine", []))

    def value(self):
        return {"from": self.start.value(), "to": self.end.value(), "size": self.size.value(),
                "growth": self.growth.value(), "max_size": self.largest.value(), "fine": self.fine.value()}


class GridEditor(QtWidgets.QWidget):
    suggestion_wanted = QtCore.Signal()  # the user chose a stretched grid, or pressed the button

    def __init__(self):
        super().__init__()
        self.kind = Choice({"equal": "Equal squares", "stretched": "Stretched: small squares where needed"})
        self.nx, self.ny = QtWidgets.QSpinBox(), QtWidgets.QSpinBox()
        for box in (self.nx, self.ny):
            box.setRange(1, 10_000_000)
        self.dx, self.dy = Number("Square width dx", 0.01), Number("Square height dy", 0.01)
        self.x0, self.y0 = Number("Origin x"), Number("Origin y")
        self.x, self.y = Axis("x"), Axis("y")
        self.suggest_button = QtWidgets.QPushButton("Fine at the solid and at the walls")
        self.equal, self.stretched, self.corner = (QtWidgets.QWidget() for _ in range(3))
        for part, widgets in ((self.equal, [row("Number of squares  x", self.nx, "y", self.ny),
                                            row("Size of a square  dx", self.dx, "dy", self.dy)]),
                              (self.corner, [row("Lower-left corner  x", self.x0, "y", self.y0)]),
                              (self.stretched, [self.x, self.y, self.suggest_button])):
            layout = QtWidgets.QVBoxLayout(part)
            layout.setContentsMargins(0, 0, 0, 0)
            for widget in widgets:
                layout.addWidget(widget)
        page = QtWidgets.QVBoxLayout(self)
        page.setContentsMargins(0, 0, 0, 0)
        for widget in (self.kind, self.equal, self.corner, self.stretched):
            page.addWidget(widget)
        self.kind.activated.connect(lambda _: self.suggestion_wanted.emit() if self.is_stretched() else None)
        self.suggest_button.clicked.connect(self.suggestion_wanted)

    def is_stretched(self):
        return self.kind.value() == "stretched"

    def show_inputs(self, advanced):
        self.equal.setVisible(not self.is_stretched())
        self.corner.setVisible(advanced and not self.is_stretched())
        self.stretched.setVisible(self.is_stretched())

    def set(self, mesh):
        self.kind.set("stretched" if is_stretched(mesh) else "equal")
        if is_stretched(mesh):
            self.x.set(mesh["x"])
            self.y.set(mesh["y"])
            return
        self.nx.setValue(mesh["nx"])
        self.ny.setValue(mesh["ny"])
        for number, value in ((self.dx, mesh["dx"]), (self.dy, mesh["dy"]),
                              (self.x0, mesh["origin"][0]), (self.y0, mesh["origin"][1])):
            number.set(value)

    def value(self):
        if self.is_stretched():
            return {"x": self.x.value(), "y": self.y.value()}
        return {"nx": self.nx.value(), "ny": self.ny.value(), "dx": self.dx.value(), "dy": self.dy.value(),
                "origin": [self.x0.value(), self.y0.value()]}

    def suggest(self, box, walls, coming_from_equal):
        """Small squares around the solid (`box`: x0, y0, x1, y1 or None) and at the `walls` (names of sides).

        Coming from equal squares, domain and smallest square are kept and the largest is four times as big.
        """
        if coming_from_equal:
            for axis, count, size, start in ((self.x, self.nx, self.dx, self.x0), (self.y, self.ny, self.dy, self.y0)):
                h, begin = size.value(), start.value()
                axis.set({"from": begin, "to": float(f"{begin + count.value() * h:.12g}"), "size": h,
                          "max_size": float(f"{4 * h:.12g}")})
        for axis, low, high, first, last in ((self.x, "left", "right", 0, 2), (self.y, "bottom", "top", 1, 3)):
            start, end = axis.start.value(), axis.end.value()
            places = [[start, start]] if low in walls else []
            if box:
                margin = 0.3 * max(box[2] - box[0], box[3] - box[1])
                a, b = max(box[first] - margin, start), min(box[last] + margin, end)
                if a < b:
                    places.append([float(f"{a:.3g}"), float(f"{b:.3g}")])
            if high in walls:
                places.append([end, end])
            axis.fine.set([[max(a, start), min(b, end)] for a, b in places])
