"""Reading the output of a run, and computing what the Results tab shows."""

import csv
import xml.etree.ElementTree as ElementTree

import numpy as np
from matplotlib.path import Path as Outline


def list_snapshots(folder):
    """[(time, file)] of a run, or None if run.pvd is missing or being written."""
    try:
        sets = ElementTree.parse(folder / "run.pvd").getroot().iter("DataSet")
        return [(float(s.get("timestep")), folder / s.get("file")) for s in sets]
    except (OSError, ElementTree.ParseError):
        return None


def read_history(folder):
    """Columns of diagnostics.csv as {name: values}; {} if there are none."""
    try:
        with open(folder / "diagnostics.csv") as file:
            names, *rows = csv.reader(file)
    except (OSError, ValueError):
        return {}
    rows = [row for row in rows if len(row) == len(names)]
    if rows and not rows[-1][-1]:
        rows.pop()  # cut off while being written
    return dict(zip(names, np.array(rows, dtype=float).T)) if rows else {}


class Snapshot:
    """Cells and flow fields at one time. All arrays have one entry per cell."""

    def __init__(self, path):
        piece = ElementTree.parse(path).getroot().find("UnstructuredGrid/Piece")
        self.points = self.array(piece.find("Points/DataArray"))[:, :2]
        cells = {a.get("Name"): self.array(a) for a in piece.findall("Cells/DataArray")}
        self.ends = cells["offsets"].astype(int)       # cell i uses the points
        self.starts = np.r_[0, self.ends[:-1]]         # corners[starts[i]:ends[i]]
        self.corners = self.points[cells["connectivity"].astype(int)]
        self.fields = {a.get("Name"): self.array(a) for a in piece.findall("CellData/DataArray")}
        self.find_squares()

    @staticmethod
    def array(element):
        values = np.array(element.text.split(), dtype=float)
        columns = int(element.get("NumberOfComponents", 1))
        return values.reshape(-1, columns) if columns > 1 else values

    def find_squares(self):
        """squares[i, j]: the cell in each grid square, -1 in the solid."""
        low = np.minimum.reduceat(self.corners, self.starts)
        high = np.maximum.reduceat(self.corners, self.starts)
        regular = self.fields["cell_kind"] == 0  # these touch grid lines on all sides
        self.lines = [self.grid_lines(np.r_[low[regular, a], high[regular, a]]) for a in (0, 1)]
        tiny = [1e-6 * np.diff(lines).min() for lines in self.lines]
        first = np.column_stack([np.searchsorted(self.lines[a], low[:, a] + tiny[a], "right") - 1 for a in (0, 1)]).clip(0)
        last = np.column_stack([np.searchsorted(self.lines[a], high[:, a] - tiny[a]) for a in (0, 1)])
        last = np.maximum(last, first + 1)
        self.squares = np.full(last.max(axis=0), -1)
        many = (last - first).prod(axis=1) > 1  # merged cells cover several squares
        for i in np.argsort(self.fields["fluid_fraction"]):  # the fullest cell keeps a shared square
            if many[i]:
                self.squares[first[i, 0]:last[i, 0], first[i, 1]:last[i, 1]] = i
        self.squares[first[~many, 0], first[~many, 1]] = np.flatnonzero(~many)
        self.first = first

    @staticmethod
    def grid_lines(values):
        """The different values, apart from rounding."""
        values = np.unique(values)
        return values[np.r_[True, np.diff(values) > 1e-9 * (values[-1] - values[0])]]

    # ---- quantities ------------------------------------------------------------------

    def polygons(self):
        return np.split(self.corners, self.ends[:-1])

    def quantities(self):
        names = ["speed", "velocity x", "velocity y", "pressure"]
        names += ["density", "Mach number"] if "density" in self.fields else ["divergence"]
        names += ["eddy viscosity"] if "eddy_viscosity" in self.fields else []
        return names + ["vorticity"]

    def quantity(self, name, gamma=1.4):
        u, v = self.fields["velocity"][:, 0], self.fields["velocity"][:, 1]
        if name == "eddy viscosity":
            return self.fields["eddy_viscosity"]
        if name == "speed":
            return np.hypot(u, v)
        if name == "velocity x":
            return u
        if name == "velocity y":
            return v
        if name == "Mach number":  # speed / speed of sound
            return np.hypot(u, v) / np.sqrt(gamma * self.fields["pressure"] / self.fields["density"])
        if name == "vorticity":  # dv/dx - du/dy
            return self.derivative(v, axis=0) - self.derivative(u, axis=1)
        return self.fields[name]

    def on_squares(self, values):
        """Cell values on the regular grid, NaN in the solid."""
        return np.where(self.squares >= 0, values[self.squares], np.nan)

    def derivative(self, values, axis):
        """Differences between neighbouring grid squares (a picture, not a precise wall value)."""
        grid = self.on_squares(values)
        # Mean of the differences to both sides; one of them where the other is solid.
        centres = 0.5 * (self.lines[axis][1:] + self.lines[axis][:-1])
        distance = np.diff(centres)[:, None] if axis == 0 else np.diff(centres)
        difference = np.diff(grid, axis=axis) / distance
        gap = np.full([1 if a == axis else n for a, n in enumerate(grid.shape)], np.nan)
        both = np.stack([np.concatenate([gap, difference], axis), np.concatenate([difference, gap], axis)])
        known = ~np.isnan(both)
        mean = np.where(known, both, 0.0).sum(axis=0) / np.maximum(known.sum(axis=0), 1)
        return mean[self.first[:, 0], self.first[:, 1]]

    # ---- places ------------------------------------------------------------------------

    def cell_at(self, x, y):
        """The cell that contains a point, or -1 in the solid and outside the domain."""
        i, j = (int(np.searchsorted(lines, v, "right")) - 1 for lines, v in zip(self.lines, (x, y)))
        if not (0 <= i < self.squares.shape[0] and 0 <= j < self.squares.shape[1]):
            return -1
        around = self.squares[max(i - 1, 0):i + 2, max(j - 1, 0):j + 2].ravel()
        for cell in dict.fromkeys([self.squares[i, j], *around]):  # its own square first
            if cell >= 0 and Outline(self.corners[self.starts[cell]:self.ends[cell]]).contains_point(
                    (x, y), radius=1e-9 * (self.lines[0][-1] - self.lines[0][0])):
                return cell
            if cell >= 0 and cell == self.squares[i, j] and self.fields["cell_kind"][cell] == 0 \
                    and self.fields["fluid_fraction"][cell] < 1 + 1e-9:
                return cell  # a point exactly on the edge of a regular square
        return -1

    def along_line(self, values, start, end, count=400):
        """Distance from `start` and the value of the cell at `count` points; NaN in the solid."""
        steps = np.linspace(0.0, 1.0, count)
        points = np.outer(1 - steps, start) + np.outer(steps, end)
        cells = np.array([self.cell_at(x, y) for x, y in points])
        return steps * np.hypot(*np.subtract(end, start)), np.where(cells >= 0, values[cells], np.nan)

    def flow_grid(self):
        """x, y, u, v at equal distances, which matplotlib needs for streamlines."""
        x, y = (lines[0] + (np.arange(len(lines) - 1) + 0.5) * (lines[-1] - lines[0]) / (len(lines) - 1)
                for lines in self.lines)
        i, j = (np.searchsorted(lines, points, "right") - 1 for lines, points in zip(self.lines, (x, y)))
        u, v = (np.ma.masked_invalid(self.on_squares(self.fields["velocity"][:, a])[np.ix_(i, j)].T) for a in (0, 1))
        return x, y, u, v
