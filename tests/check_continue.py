#!/usr/bin/env python3
"""A run that is stopped and continued must give the output of a run that is not.

usage: check_continue.py <cfd_playground> <config.json> <work directory>
"""

import json
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path


def main():
    solver, config, work = sys.argv[1], json.loads(Path(sys.argv[2]).read_text()), Path(sys.argv[3])
    config["time"]["end"] *= 3  # long enough to be stopped on the way
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    case = work / "case.json"
    case.write_text(json.dumps(config))

    def command(name, *options):
        return [solver, "run", str(case), "--threads", "1", "--output-dir", str(work / name), *options]

    subprocess.run(command("whole"), check=True, stdout=subprocess.DEVNULL)
    whole = (work / "whole" / "diagnostics.csv").read_text()

    # Stop three times on the way (as soon as the last start has made some progress).
    start, stops, finished = [], 0, False
    log = work / "parts" / "diagnostics.csv"
    while not finished:
        process = subprocess.Popen(command("parts", *start), stdout=subprocess.PIPE, text=True)
        if stops < 3:
            size = log.stat().st_size if start else 0
            while process.poll() is None and not (log.exists() and log.stat().st_size > size + 100):
                time.sleep(0.001)
            process.send_signal(signal.SIGTERM)
        text = process.communicate()[0]
        assert process.returncode == 0, text
        finished = "finished:" in text
        stops += not finished
        start = ["--continue"]
    assert stops > 0, "the run was too short to be stopped"
    assert log.read_text() == whole, "the continued run differs"
    last = sorted((work / "whole").glob("*.vtu"))[-1].name
    assert (work / "parts" / last).read_bytes() == (work / "whole" / last).read_bytes(), "the last snapshot differs"

    # Another grid must be refused.
    if "nx" in config["mesh"]:
        config["mesh"]["nx"] += 1
    else:
        config["mesh"]["x"]["size"] *= 0.8
    case.write_text(json.dumps(config))
    refused = subprocess.run(command("parts", "--continue"), capture_output=True, text=True)
    assert refused.returncode == 1 and "another grid" in refused.stderr, refused.stderr
    print(f"stopped {stops} times, same output")


if __name__ == "__main__":
    main()
