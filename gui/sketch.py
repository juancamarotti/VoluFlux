"""Drawing of the case: domain, solid and boundaries. The solid can be moved or drawn with the mouse."""

import math

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.backends.qt_compat import QtCore
from matplotlib.figure import Figure
from matplotlib.path import Path as Outline

from case_checks import domain
from grid import grid_lines, is_stretched

COLOURS = {"slip_wall": "black", "no_slip_wall": "black", "moving_wall": "tab:purple", "inflow": "tab:blue",
           "farfield": "tab:blue", "characteristic": "tab:cyan", "outflow": "tab:red", "transmissive": "tab:orange"}
CLOSE_PIXELS = 12  # a click this near the first corner closes the polygon


class Sketch(FigureCanvasQTAgg):
    solid_moved = QtCore.Signal(float, float)  # dx, dy
    polygon_drawn = QtCore.Signal(object)      # list of [x, y]

    def __init__(self):
        super().__init__(Figure(layout="constrained"))
        self.axes = self.figure.add_subplot()
        self.vertices = None  # the solid
        self.corners = None   # corners clicked so far; None: not drawing
        self.grab = None      # where the solid was picked up
        self.mpl_connect("button_press_event", self.press)
        self.mpl_connect("motion_notify_event", self.motion)
        self.mpl_connect("button_release_event", self.release)

    def show_case(self, config, kinds):
        """Draw `config`; `kinds` gives (word, description) of the condition on each side."""
        self.config, self.kinds = config, kinds
        mesh, (x0, y0, x1, y1) = config["mesh"], domain(config)
        self.vertices = config["geometry"]["vertices"] if config["geometry"] else None
        self.quantum = 10.0 ** (math.floor(math.log10(max(x1 - x0, y1 - y0))) - 3)  # mouse positions are rounded to it
        axes = self.axes
        axes.clear()
        (xs, ys), stretched = grid_lines(mesh), is_stretched(mesh)
        if stretched or max(len(xs), len(ys)) <= 101:  # finer equal squares would only be a grey area
            every = 5 if stretched and max(len(xs), len(ys)) > 101 else 1  # each 5th line still shows the stretching
            axes.vlines(xs[::every], y0, y1, color="0.88", lw=0.5)
            axes.hlines(ys[::every], x0, x1, color="0.88", lw=0.5)
        if self.vertices and self.corners is None:
            axes.fill(*zip(*self.vertices), color="0.55", zorder=2)
        ends = {"left": ([x0, x0], [y0, y1]), "right": ([x1, x1], [y0, y1]),
                "bottom": ([x0, x1], [y0, y0]), "top": ([x0, x1], [y1, y1])}
        used = {}
        for side, (x, y) in ends.items():
            word, description = kinds[side]
            used[description], = axes.plot(x, y, color=COLOURS[word], lw=4, solid_capstyle="butt")
        axes.legend(used.values(), used.keys(), loc="lower center", bbox_to_anchor=(0.5, 1.0), ncols=2, frameon=False)
        if self.corners:
            axes.plot(*zip(*self.corners), "o-", color="tab:green", zorder=4)
        margin = 0.04 * max(x1 - x0, y1 - y0)
        axes.set_xlim(x0 - margin, x1 + margin)
        axes.set_ylim(y0 - margin, y1 + margin)
        axes.set_aspect("equal")
        self.draw_idle()

    def set_drawing(self, on):
        """Start or give up drawing a polygon."""
        self.corners = [] if on else None
        self.show_case(self.config, self.kinds)

    def rounded(self, value):
        return round(round(value / self.quantum) * self.quantum, 12)

    # ---- mouse -------------------------------------------------------------------------

    def press(self, event):
        if event.inaxes is not self.axes:
            return
        if self.corners is not None:
            self.click_corner(event)
        elif event.button == 1 and self.vertices and Outline(self.vertices).contains_point((event.xdata, event.ydata)):
            self.grab = (event.xdata, event.ydata)
            # Only the outline moves: the rest is restored from this copy, which is fast.
            self.background = self.copy_from_bbox(self.axes.bbox)
            self.outline, = self.axes.plot([], [], "--", color="tab:green", animated=True)

    def click_corner(self, event):
        if event.button == 3:  # right click: remove the last corner
            self.corners = self.corners[:-1]
        else:
            if len(self.corners) >= 3:
                x, y = self.axes.transData.transform(self.corners[0])
                if math.hypot(event.x - x, event.y - y) < CLOSE_PIXELS:
                    corners, self.corners = self.corners, None
                    self.polygon_drawn.emit(corners)
                    return
            corner = [self.rounded(event.xdata), self.rounded(event.ydata)]
            if not self.corners or self.corners[-1] != corner:
                self.corners.append(corner)
        self.show_case(self.config, self.kinds)

    def motion(self, event):
        if self.grab is None or event.inaxes is not self.axes:
            return
        dx, dy = event.xdata - self.grab[0], event.ydata - self.grab[1]
        ring = [*self.vertices, self.vertices[0]]
        self.outline.set_data([x + dx for x, _ in ring], [y + dy for _, y in ring])
        self.restore_region(self.background)
        self.axes.draw_artist(self.outline)
        self.blit(self.axes.bbox)

    def release(self, event):
        if self.grab is None:
            return
        grab, self.grab = self.grab, None
        self.outline.remove()
        dx = dy = 0.0
        if event.inaxes is self.axes:
            dx, dy = self.rounded(event.xdata - grab[0]), self.rounded(event.ydata - grab[1])
        if dx or dy:
            self.solid_moved.emit(dx, dy)
        else:
            self.draw_idle()
