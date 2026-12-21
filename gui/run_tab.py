"""Run tab: starts the solver, plots diagnostics.csv while it grows, shows the log."""

import time as clock
from pathlib import Path

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.backends.qt_compat import QtCore, QtWidgets
from matplotlib.figure import Figure

from widgets import row

ROOT = Path(__file__).resolve().parent.parent
SOLVERS = [ROOT / "build-rel" / "cfd_playground", ROOT / "build" / "cfd_playground"]
REFRESH_MS = 1000  # how often the plot is updated
MAX_POINTS = 2000  # a curve with more points looks the same but takes longer to draw


class RunTab(QtWidgets.QWidget):
    updated = QtCore.Signal()      # new data
    finished = QtCore.Signal(str)  # the solver ended: a message for the user
    continue_requested = QtCore.Signal(object)  # the folder of the stopped run

    def __init__(self):
        super().__init__()
        self.quantity = QtWidgets.QComboBox()
        self.threads = QtWidgets.QSpinBox()
        self.threads.setRange(1, 64)
        self.threads.setValue(8)
        self.stop_button = QtWidgets.QPushButton("Stop")
        self.stop_button.setEnabled(False)
        self.continue_button = QtWidgets.QPushButton("Continue")
        self.continue_button.setEnabled(False)
        self.remaining = QtWidgets.QLabel()
        self.progress = QtWidgets.QProgressBar()
        self.canvas = FigureCanvasQTAgg(Figure(layout="constrained"))
        self.axes = self.canvas.figure.add_subplot()
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumHeight(140)
        page = QtWidgets.QVBoxLayout(self)
        page.addWidget(row("Plot", self.quantity, "Threads (next run)", self.threads, self.stop_button,
                           self.continue_button))
        page.addWidget(self.canvas, stretch=1)
        page.addWidget(row(self.progress, self.remaining))
        page.addWidget(self.log)

        # The solver runs in the background; the window never waits for it.
        self.process = QtCore.QProcess(self)
        self.process.setProcessChannelMode(QtCore.QProcess.ProcessChannelMode.MergedChannels)
        self.timer = QtCore.QTimer(self)
        self.timer.setInterval(REFRESH_MS)
        self.stop_button.clicked.connect(self.stop)
        self.continue_button.clicked.connect(lambda: self.continue_requested.emit(self.folder))
        self.quantity.currentTextChanged.connect(self.draw)
        self.timer.timeout.connect(self.refresh)
        self.process.readyRead.connect(self.read_log)
        self.process.finished.connect(self.solver_finished)
        self.process.errorOccurred.connect(self.solver_failed_to_start)
        self.csv = None
        self.clear()

    def clear(self):
        if self.csv:
            self.csv.close()
        self.csv, self.partial_line = None, ""
        self.names, self.rows = [], []
        self.stopped = False

    def is_running(self):
        return self.process.state() != QtCore.QProcess.ProcessState.NotRunning

    def start(self, folder, end_time, resume=False):
        """Run folder/case.json, from the beginning or from its saved state.
        Returns False if the solver has not been built."""
        solver = next((path for path in SOLVERS if path.exists()), None)
        if solver is None:
            self.finished.emit("Solver not found: build VoluFlux first (see README.md)")
            return False
        self.clear()
        self.log.clear()
        self.folder, self.resume = folder, resume
        self.first = None  # (wall-clock time, simulated time) of the first data
        self.remaining.clear()
        self.end_time, self.csv_path = end_time, folder / "diagnostics.csv"
        self.progress.setValue(0)
        self.stop_button.setEnabled(True)
        self.continue_button.setEnabled(False)
        self.timer.start()
        options = ["--continue"] if resume else []
        self.process.start(str(solver), ["run", str(folder / "case.json"), "--output-dir", str(folder),
                                         "--threads", str(self.threads.value()), *options])
        return True

    def stop(self):
        """Ask the solver to finish its step, save its state and end."""
        self.stopped = True
        self.process.terminate()

    def kill(self):
        """End the solver without telling anyone (the window closes)."""
        self.timer.stop()
        self.process.blockSignals(True)
        if self.is_running():
            self.process.terminate()
            self.process.waitForFinished(3000)

    def read_log(self):
        self.log.appendPlainText(bytes(self.process.readAll()).decode(errors="replace").rstrip())

    def refresh(self):
        """Read the lines that are new in diagnostics.csv, then draw."""
        if self.csv is None:
            if not self.csv_path.exists():
                return  # still building the mesh
            if self.resume and "continuing at step" not in self.log.toPlainText():
                return  # the solver has not yet prepared the old file for the new rows
            self.csv = open(self.csv_path)
        lines = (self.partial_line + self.csv.read()).split("\n")
        self.partial_line = lines.pop()  # the solver may be in the middle of a line
        if lines and not self.names:
            self.names = lines.pop(0).split(",")
            self.fill_quantities()
        if lines:
            self.rows += [[float(value) for value in line.split(",")] for line in lines]
            time = self.rows[-1][self.names.index("time")]
            self.progress.setValue(round(100 * time / self.end_time))
            self.estimate(time)
            self.draw()
        self.updated.emit()

    def estimate(self, time):
        """Remaining time, if the run goes on as fast as so far."""
        now = clock.monotonic()
        if self.first is None:
            self.first = (now, time)
        elapsed, done = now - self.first[0], time - self.first[1]
        if elapsed > 3 and done > 0:
            seconds = (self.end_time - time) * elapsed / done
            self.remaining.setText(f"about {seconds:.0f} s left" if seconds < 90 else f"about {seconds / 60:.0f} min left")

    def fill_quantities(self):
        """Offer the columns of the file, keeping the previous choice if it exists."""
        previous = self.quantity.currentText()
        self.quantity.clear()
        self.quantity.addItems([name for name in self.names if name not in ("step", "time")])
        for name in (previous, "kinetic_energy", "force_x"):
            if name in self.names:
                self.quantity.setCurrentText(name)
                break

    def draw(self):
        name = self.quantity.currentText()
        if not self.rows or name not in self.names:
            return
        x, y = self.names.index("time"), self.names.index(name)
        self.axes.clear()
        rows = self.rows[::len(self.rows) // MAX_POINTS + 1]
        self.axes.plot([values[x] for values in rows], [values[y] for values in rows])
        self.axes.set_xlabel("time")
        self.axes.set_ylabel(name)
        self.axes.grid(alpha=0.3)
        self.canvas.draw_idle()

    def solver_finished(self, exit_code):
        self.timer.stop()
        self.read_log()
        self.refresh()
        self.stop_button.setEnabled(False)
        self.remaining.clear()
        self.stopped = self.stopped and "finished:" not in self.log.toPlainText()  # it may end before the click arrives
        self.continue_button.setEnabled(self.stopped and (self.folder / "checkpoint.bin").exists())
        lines = self.log.toPlainText().splitlines()
        last_line = lines[-1] if lines else ""
        if self.stopped:
            self.finished.emit("Stopped. Continue goes on from here.")
        elif exit_code == 0:
            self.progress.setValue(100)
            self.finished.emit("Finished: see the Results tab")
        else:
            self.finished.emit(f"The solver stopped: {last_line}")

    def solver_failed_to_start(self, error):
        if error == QtCore.QProcess.ProcessError.FailedToStart:
            self.timer.stop()
            self.stop_button.setEnabled(False)
            self.finished.emit(f"Could not start the solver: {self.process.errorString()}")
