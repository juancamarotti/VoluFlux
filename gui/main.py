#!/usr/bin/env python3
"""VoluFlux GUI: set up a case, run it and look at the results.

    Case tab  -> case.json -> cfd_playground -> diagnostics.csv -> Run tab
                                             -> snapshots .vtu  -> Results tab

The GUI never calls the solver code: it only writes and reads files.
"""

import json
import sys
from pathlib import Path

from matplotlib.backends.qt_compat import QtWidgets

from case_tab import CaseError, CaseTab
from results_tab import ResultsTab
from run_tab import RunTab
from snapshot import read_history

RUNS = Path(__file__).resolve().parent / "out"  # one folder per case


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, runs=RUNS):
        super().__init__()
        self.runs = runs
        self.setWindowTitle("VoluFlux")
        self.resize(1150, 750)
        self.case, self.run, self.results = CaseTab(), RunTab(), ResultsTab(runs)
        self.tabs = QtWidgets.QTabWidget()
        for tab, title in ((self.case, "1. Case"), (self.run, "2. Run"), (self.results, "3. Results")):
            self.tabs.addTab(tab, title)
        self.setCentralWidget(self.tabs)

        # The tabs do not know each other; they are connected here.
        self.case.run_requested.connect(self.start)
        self.run.updated.connect(self.results.look_for_snapshots)
        self.run.finished.connect(self.run_finished)
        self.run.continue_requested.connect(self.continue_run)

    def start(self):
        """Write the case to its own folder and run it there."""
        if self.run.is_running():
            self.statusBar().showMessage("A case is still running: stop it first")
            return
        try:
            name, config = self.case.name(), self.case.config()
        except CaseError as error:
            self.statusBar().showMessage(str(error))
            return
        folder = self.runs / name
        resume = False
        if (folder / "diagnostics.csv").exists():
            answer = self.ask_about_results(name, self.can_continue(folder, config))
            if answer == "cancel":
                return
            resume = answer == "continue"
        folder.mkdir(parents=True, exist_ok=True)
        if not resume:
            for old in [*folder.glob("snapshot_*.vtu"), *(folder / n for n in ("run.pvd", "diagnostics.csv",
                                                                                "checkpoint.bin"))]:
                old.unlink(missing_ok=True)
        (folder / "case.json").write_text(json.dumps(config, indent=2) + "\n")
        self.launch(folder, config, resume)

    def continue_run(self, folder):
        """Continue button of the Run tab: the case as it was started."""
        self.launch(folder, json.loads((folder / "case.json").read_text()), resume=True)

    def launch(self, folder, config, resume):
        if self.run.start(folder, config["time"]["end"], resume):
            self.case.run_button.setEnabled(False)
            self.results.show_run(folder)
            self.tabs.setCurrentWidget(self.run)
            self.statusBar().showMessage(f"{'Continuing' if resume else 'Running'} {folder.name} ...")

    @staticmethod
    def can_continue(folder, config):
        """The saved state fits only the same grid, solid and solver, and must be before the end time."""
        try:
            old = json.loads((folder / "case.json").read_text())
            time = read_history(folder)["time"][-1]
            same = all(old[key] == config[key] for key in ("mesh", "geometry"))
            same = same and all(old["solver"].get(key, "none") == config["solver"].get(key, "none")
                                for key in ("type", "turbulence"))
        except (OSError, ValueError, KeyError):
            return False
        return same and (folder / "checkpoint.bin").exists() and time < config["time"]["end"] * (1 - 1e-9)

    def ask_about_results(self, name, can_continue):
        """'continue', 'replace' or 'cancel'."""
        box = QtWidgets.QMessageBox(self)
        roles = QtWidgets.QMessageBox.ButtonRole
        box.setWindowTitle("This case has results")
        text = f"'{name}' already has results."
        buttons = {}
        if can_continue:
            text += "\n\nContinue: go on from the saved state, with the settings of the form."
            buttons[box.addButton("Continue", roles.AcceptRole)] = "continue"
        box.setText(text + "\n\nReplace: delete them and start again.\nTo keep them, cancel and give the case another name.")
        buttons[box.addButton("Replace", roles.DestructiveRole)] = "replace"
        cancel = box.addButton("Cancel", roles.RejectRole)
        box.setDefaultButton(cancel)
        box.exec_() if hasattr(box, "exec_") else box.exec()
        return buttons.get(box.clickedButton(), "cancel")

    def run_finished(self, message):
        self.case.run_button.setEnabled(True)
        self.results.look_for_snapshots()
        self.statusBar().showMessage(message)

    def closeEvent(self, event):
        self.run.kill()  # the solver saves its state; the run can be continued later
        event.accept()


if __name__ == "__main__":
    app = QtWidgets.QApplication(sys.argv)
    window = MainWindow()
    window.show()
    sys.exit(app.exec_() if hasattr(app, "exec_") else app.exec())
