"""Results tab: pictures of the flow with a slider through time, values and graphs."""

import functools
import xml.etree.ElementTree as ElementTree
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.backends.qt_compat import QtCore, QtWidgets
from matplotlib.collections import PolyCollection
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch

from graph_panel import GraphPanel, read_case
from snapshot import Snapshot, list_snapshots
from widgets import row

PLAY_MS = 300  # time between two pictures of the animation
SIGNED = ("vorticity", "velocity y", "divergence")  # colour range symmetric about zero


class ResultsTab(QtWidgets.QWidget):
    def __init__(self, runs):
        super().__init__()
        self.runs = runs
        self.folder, self.snapshots = None, []  # snapshots: (time, path)
        self.read = functools.lru_cache(maxsize=30)(Snapshot)
        self.make_inputs()
        self.place_inputs()
        self.connect_inputs()
        self.list_runs()
        if self.run_list.count():
            self.show_run(self.run_list.itemData(0))

    def make_inputs(self):
        self.run_list = QtWidgets.QComboBox()
        self.open_button = QtWidgets.QPushButton("Open folder ...")
        self.quantity = QtWidgets.QComboBox()
        self.colours = QtWidgets.QComboBox()
        self.colours.addItems(["viridis", "turbo", "RdBu_r", "gray"])
        self.lock = QtWidgets.QCheckBox("Keep colour range")
        self.edges = QtWidgets.QCheckBox("Cells")
        self.streamlines = QtWidgets.QCheckBox("Streamlines")
        self.graph_box = QtWidgets.QCheckBox("Graph")
        self.play_button = QtWidgets.QPushButton("Play")
        self.play_button.setCheckable(True)
        self.slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.time_label = QtWidgets.QLabel("no results yet")
        self.value_label = QtWidgets.QLabel()
        self.canvas = FigureCanvasQTAgg(Figure(layout="constrained"))
        self.canvas.setMinimumHeight(120)  # matplotlib fails without any height
        self.toolbar = NavigationToolbar2QT(self.canvas, self)  # zoom, move, save the picture
        self.graph = GraphPanel(self.read)
        self.graph.hide()
        self.cells = None  # the drawn polygons
        self.line = None   # ((x, y), (x, y)) of the graph
        self.pressed = None
        self.point = None  # where a value was asked for

    def place_inputs(self):
        picture = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(picture)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.canvas, stretch=1)
        layout.addWidget(row(self.play_button, self.slider, self.time_label))
        layout.addWidget(row(self.toolbar, self.value_label))
        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        splitter.addWidget(picture)
        splitter.addWidget(self.graph)
        splitter.setSizes([430, 270])
        splitter.setChildrenCollapsible(False)
        page = QtWidgets.QVBoxLayout(self)
        page.addWidget(row("Run", self.run_list, self.open_button, "Show", self.quantity, "Colours", self.colours,
                           self.lock, self.edges, self.streamlines, self.graph_box))
        page.addWidget(splitter, stretch=1)

    def connect_inputs(self):
        self.timer = QtCore.QTimer(self)
        self.timer.setInterval(PLAY_MS)
        self.timer.timeout.connect(self.next_picture)
        self.play_button.toggled.connect(lambda on: self.timer.start() if on else self.timer.stop())
        self.run_list.activated.connect(lambda _: self.show_run(self.run_list.currentData()))
        self.open_button.clicked.connect(self.open)
        self.slider.valueChanged.connect(self.draw)
        self.quantity.currentIndexChanged.connect(lambda _: self.lock.setChecked(False))  # another scale
        for signal in (self.quantity.currentIndexChanged, self.colours.currentIndexChanged, self.lock.toggled,
                       self.edges.toggled, self.streamlines.toggled):
            signal.connect(self.draw)
        self.graph_box.toggled.connect(self.graph.setVisible)
        self.graph_box.toggled.connect(self.draw)
        self.graph.kind.changed.connect(self.draw)  # the line is shown only for its graph
        self.canvas.mpl_connect("button_press_event", self.press)
        self.canvas.mpl_connect("motion_notify_event", self.motion)
        self.canvas.mpl_connect("button_release_event", self.release)

    # ---- which run -------------------------------------------------------------------

    def list_runs(self):
        self.run_list.clear()
        for pvd in sorted(self.runs.glob("*/run.pvd"), key=lambda p: -p.stat().st_mtime):  # newest first
            self.run_list.addItem(pvd.parent.name, pvd.parent)

    def label(self, folder):
        return folder.name if folder.parent == self.runs else f"{folder.parent.name}/{folder.name}"

    def open(self):
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, "Folder with run.pvd", str(self.runs.parent.parent))
        if folder:
            self.show_run(Path(folder))

    def show_run(self, folder):
        self.play_button.setChecked(False)
        self.lock.setChecked(False)
        self.folder, self.snapshots, self.cells = Path(folder), [], None
        self.line = self.point = None
        self.read.cache_clear()
        self.canvas.figure.clear()
        self.canvas.draw_idle()
        self.time_label.setText("no pictures yet")
        self.value_label.setText("Click: value. Drag: line for the graph.")
        self.gamma = (read_case(self.folder) or {}).get("gas", {}).get("gamma", 1.4)
        if self.run_list.findText(self.label(self.folder)) < 0:
            self.run_list.insertItem(0, self.label(self.folder), self.folder)
        self.run_list.setCurrentIndex(self.run_list.findText(self.label(self.folder)))
        self.graph.set_runs({self.run_list.itemText(k): self.run_list.itemData(k) for k in range(self.run_list.count())})
        self.graph.set_run(self.folder)
        self.look_for_snapshots()

    def look_for_snapshots(self):
        """Read run.pvd again; follow the newest picture if the slider is at the end."""
        found = list_snapshots(self.folder) if self.folder else None
        if not found or len(found) == len(self.snapshots):
            return
        at_end = self.slider.value() >= len(self.snapshots) - 1
        self.snapshots = found
        self.slider.blockSignals(True)
        self.slider.setRange(0, len(found) - 1)
        if at_end:
            self.slider.setValue(len(found) - 1)
        self.slider.blockSignals(False)
        self.draw()

    def next_picture(self):
        self.slider.setValue((self.slider.value() + 1) % max(len(self.snapshots), 1))

    # ---- the picture -----------------------------------------------------------------

    def draw(self, *_):
        if not self.isVisible() or not self.snapshots or self.slider.value() >= len(self.snapshots):
            return  # drawn by showEvent() when the tab is opened
        time, path = self.snapshots[self.slider.value()]
        try:
            self.snapshot = self.read(path)
        except (OSError, ElementTree.ParseError):
            self.time_label.setText(f"cannot read {path.name}")
            return
        self.offer_quantities()
        name = self.quantity.currentText()
        self.values = self.snapshot.quantity(name, self.gamma)
        if self.cells is None:
            self.draw_cells()
        self.cells.set_array(self.values)
        self.cells.set_cmap(self.colours.currentText())
        self.cells.set_edgecolor("black" if self.edges.isChecked() else "face")
        if not self.lock.isChecked():
            self.cells.set_clim(*self.colour_range(name, self.values))
        self.colour_bar.set_label(name)
        self.draw_streamlines()
        self.show_line()
        self.show_value()
        self.time_label.setText(f"t = {time:.4g}   ({self.slider.value() + 1} of {len(self.snapshots)})")
        self.canvas.draw_idle()
        self.graph.show_state(self.folder, self.label(self.folder), time, name, self.line)

    def showEvent(self, event):
        super().showEvent(event)
        self.draw()

    def offer_quantities(self):
        names = self.snapshot.quantities()
        if names != [self.quantity.itemText(k) for k in range(self.quantity.count())]:  # another solver
            previous = self.quantity.currentText()
            self.quantity.blockSignals(True)
            self.quantity.clear()
            self.quantity.addItems(names)
            self.quantity.setCurrentIndex(max(self.quantity.findText(previous), 0))
            self.quantity.blockSignals(False)

    def draw_cells(self):
        """The mesh is the same at all times, so it is drawn once per run."""
        figure = self.canvas.figure
        figure.clear()
        self.axes = figure.add_subplot(facecolor="0.8")  # the solid stays grey
        self.cells = PolyCollection(self.snapshot.polygons(), linewidths=0.3)
        self.axes.add_collection(self.cells)
        (x0, y0), (x1, y1) = self.snapshot.points.min(axis=0), self.snapshot.points.max(axis=0)
        self.axes.set_xlim(x0, x1)
        self.axes.set_ylim(y0, y1)
        self.axes.set_aspect("equal")
        self.colour_bar = figure.colorbar(self.cells, ax=self.axes, extend="both", aspect=40,
                                          orientation="horizontal" if x1 - x0 > 1.5 * (y1 - y0) else "vertical")
        if self.line is None:
            self.line = ((x0, 0.5 * (y0 + y1)), (x1, 0.5 * (y0 + y1)))
        self.line_mark, = self.axes.plot([], [], "-o", color="magenta", lw=1.2, ms=3)
        self.point_mark, = self.axes.plot([], [], "+", color="magenta", ms=12, mew=2)
        self.stream = None

    def draw_streamlines(self):
        if self.stream is not None:
            self.stream.lines.remove()
            for patch in [p for p in self.axes.patches if isinstance(p, FancyArrowPatch)]:
                patch.remove()
            self.stream = None
        x, y, u, v = self.snapshot.flow_grid()
        if self.streamlines.isChecked() and len(x) > 1 and len(y) > 1 and np.hypot(u, v).max() > 0:
            limits = self.axes.axis()
            self.stream = self.axes.streamplot(x, y, u, v, density=1.3, color="black", linewidth=0.6, arrowsize=0.7)
            self.axes.axis(limits)

    @staticmethod
    def colour_range(name, values):
        if name in SIGNED:  # symmetric, and a few extreme cells at the wall must not hide the rest
            limit = np.percentile(np.abs(values), 99) or np.abs(values).max() or 1.0
            return -limit, limit
        low, high = values.min(), values.max()
        return (low, high) if high > low else (low - 0.5, high + 0.5)

    # ---- mouse: click = value, drag = line -------------------------------------------------

    def press(self, event):
        if self.cells is not None and event.inaxes is self.axes and event.button == 1 and not self.toolbar.mode:
            self.pressed = event
            self.line_mark.set_visible(False)
            self.canvas.draw()
            self.background = self.canvas.copy_from_bbox(self.axes.bbox)

    def motion(self, event):
        if self.pressed is None or event.inaxes is not self.axes:
            return
        self.line_mark.set_visible(True)
        self.line_mark.set_data([self.pressed.xdata, event.xdata], [self.pressed.ydata, event.ydata])
        self.canvas.restore_region(self.background)
        self.axes.draw_artist(self.line_mark)
        self.canvas.blit(self.axes.bbox)

    def release(self, event):
        if self.pressed is None:
            return
        start, self.pressed = self.pressed, None
        if event.inaxes is self.axes and np.hypot(event.x - start.x, event.y - start.y) > 5:
            self.line = ((start.xdata, start.ydata), (event.xdata, event.ydata))
            self.graph.kind.set("line")
            self.graph_box.setChecked(True)
        else:
            self.point = (start.xdata, start.ydata)
        self.draw()

    def show_line(self):
        shown = self.graph_box.isChecked() and self.graph.kind.value() == "line"
        self.line_mark.set_visible(shown)
        self.line_mark.set_data(*zip(*self.line))

    def show_value(self):
        if self.point is None:
            return
        x, y = self.point
        cell = self.snapshot.cell_at(x, y)
        value = f"{self.values[cell]:.5g}" if cell >= 0 else "solid"
        self.point_mark.set_data([x], [y])
        self.value_label.setText(f"({x:.4g}, {y:.4g}): {self.quantity.currentText()} = {value}")
