"""What a config means physically, and likely mistakes in it.

Everything here is computed from the config alone, before the run. The solver
makes its own, stricter checks; these are hints for a person.
"""

import math

import numpy as np

from grid import grid_lines, is_stretched

GAS = "compressible_euler"
SIDES = ("left", "right", "bottom", "top")


def domain(config):
    """x0, y0, x1, y1 of the grid."""
    mesh = config["mesh"]
    if is_stretched(mesh):
        return mesh["x"]["from"], mesh["y"]["from"], mesh["x"]["to"], mesh["y"]["to"]
    x0, y0 = mesh["origin"]
    return x0, y0, x0 + mesh["nx"] * mesh["dx"], y0 + mesh["ny"] * mesh["dy"]


def smallest_square(config):
    """Smallest dx and smallest dy."""
    mesh = config["mesh"]
    if is_stretched(mesh):
        return tuple(float(np.diff(lines).min()) for lines in grid_lines(mesh))
    return mesh["dx"], mesh["dy"]


def solid_box(config):
    """x0, y0, x1, y1 around the solid, or None."""
    if not config["geometry"]:
        return None
    xs, ys = zip(*config["geometry"]["vertices"])
    return min(xs), min(ys), max(xs), max(ys)


def kind(condition):
    return condition["type"] if isinstance(condition, dict) else condition


def reference(config):
    """(density, speed, length) that characterise the flow.

    Length: the larger side of the box around the solid; without a solid, the
    moving wall or the domain height. Speed: the mean inflow (2/3 of the peak of
    a parabola), the far field, a moving wall or the initial flow.
    """
    x0, y0, x1, y1 = domain(config)
    box, boundaries, initial = solid_box(config), config["boundaries"], config["initial"]
    length = max(box[2] - box[0], box[3] - box[1]) if box else y1 - y0
    if config["solver"]["type"] == GAS:
        if "farfield" in boundaries:
            state = boundaries["farfield"]
        elif initial["type"] == "uniform":
            state = initial
        else:
            state = max(initial["left"], initial["right"], key=lambda s: math.hypot(*s["velocity"]))
        return state["rho"], math.hypot(*state["velocity"]), length
    inflow = [math.hypot(*b["velocity"]) * (2 / 3 if b["profile"] == "parabolic" else 1)
              for b in boundaries.values() if kind(b) == "inflow"]
    walls = {side: math.hypot(*b["velocity"]) for side, b in boundaries.items() if kind(b) == "moving_wall"}
    if walls and not inflow and not box and max(walls, key=walls.get) in ("bottom", "top"):
        length = x1 - x0
    speed = max(inflow or walls.values() or [0.0]) or math.hypot(*initial["velocity"])
    return config["solver"]["density"], speed, length


def mach_number(config):
    """Mach number of the reference state of a gas."""
    boundaries, initial = config["boundaries"], config["initial"]
    if "farfield" not in boundaries and initial["type"] != "uniform":
        return None  # a shock tube has no single one
    state = boundaries.get("farfield", initial)
    if state["rho"] <= 0 or state["pressure"] <= 0:
        return None
    return math.hypot(*state["velocity"]) / math.sqrt(config["gas"]["gamma"] * state["pressure"] / state["rho"])


def reynolds_number(config):
    _, speed, length = reference(config)
    viscosity = config["solver"]["viscosity"]
    return speed * length / viscosity if viscosity > 0 else math.inf


def is_turbulent(config):
    return config["solver"].get("turbulence", "none") != "none"


def wall_y_plus(config):
    """Rough y⁺ of the first cell centre, from the friction of a turbulent boundary layer on a flat plate."""
    _, speed, _ = reference(config)
    reynolds = reynolds_number(config)
    if speed <= 0 or not math.isfinite(reynolds):
        return 0.0
    friction_speed = speed * math.sqrt(0.5 * 0.059 * reynolds**-0.2)
    return 0.5 * min(smallest_square(config)) * friction_speed / config["solver"]["viscosity"]


def estimated_steps(config):
    """Steps to the end time on uncut squares; cut cells and faster flow need more."""
    solver = config["solver"]
    dx, dy = smallest_square(config)
    if solver["type"] == GAS:
        states = [config["boundaries"].get("farfield"), config["initial"].get("left"), config["initial"].get("right")]
        if config["initial"]["type"] == "uniform":
            states.append(config["initial"])
        rate = 0.0
        for s in filter(None, states):
            sound = math.sqrt(config["gas"]["gamma"] * s["pressure"] / s["rho"])
            rate = max(rate, 2 * (abs(s["velocity"][0]) + sound) / dx + 2 * (abs(s["velocity"][1]) + sound) / dy)
    else:
        velocities = [b["velocity"] for b in config["boundaries"].values() if isinstance(b, dict) and "velocity" in b]
        velocities.append(config["initial"]["velocity"])
        factor = 2 if solver["convection"] == "linear" else 1
        convection = max(abs(u) / dx + abs(v) / dy for u, v in velocities)
        rate = factor * convection + 2 * solver["viscosity"] * (1 / dx**2 + 1 / dy**2)
    return config["time"]["end"] * rate / config["time"]["cfl"]


def expectation(config):
    """One sentence on the flow to expect."""
    if config["solver"]["type"] == GAS:
        mach = mach_number(config)
        if mach is None:
            return "Two states meet: expect a shock, a contact and an expansion wave."
        if not config["geometry"]:
            return ""
        if mach > 1:
            return "Supersonic: expect shocks in front of or at the solid."
        if mach > 0.7:
            return "Close to the speed of sound: the flow may become supersonic beside the solid."
        return "Subsonic: smooth flow, pressure waves leave through the sides."
    if is_turbulent(config):
        return "Average turbulent flow: small vortices are modelled, not shown."
    if not config["geometry"]:
        return ""
    reynolds = reynolds_number(config)
    for limit, text in ((5, "Very viscous: the flow closes smoothly behind a round solid."),
                        (47, "Expect a steady pair of vortices behind a round solid."),
                        (190, "Expect vortices leaving a round solid in turn (a vortex street).")):
        if reynolds < limit:
            return text
    return "Expect irregular vortices. A real flow would be three-dimensional; this one is flat."


def facts(config):
    """Short lines about the case."""
    x0, y0, x1, y1 = domain(config)
    xs, ys = grid_lines(config["mesh"])
    squares = (len(xs) - 1) * (len(ys) - 1)
    lines = [f"Domain {x1 - x0:.4g} × {y1 - y0:.4g}, {squares:,} squares"]
    if is_stretched(config["mesh"]):
        dx, dy = smallest_square(config)
        equal = (x1 - x0) / dx * (y1 - y0) / dy
        lines[0] += f" ({len(xs) - 1} × {len(ys) - 1}; {float(f'{equal / squares:.2g}'):,.4g} times fewer than equal squares this small)"
    _, speed, length = reference(config)
    if config["solver"]["type"] == GAS:
        mach = mach_number(config)
        if mach is not None:
            lines.append(f"Mach number {mach:.3g}")
    else:
        reynolds = reynolds_number(config)
        lines.append(f"Reynolds number {reynolds:.4g}  (speed {speed:.3g} × length {length:.3g} / viscosity)")
        if is_turbulent(config):
            lines.append(f"First cell at a wall: y⁺ about {wall_y_plus(config):.2g}")
    box = solid_box(config)
    if box:
        lines.append(f"Squares across the solid: {cells_across(config, box):.3g}")
    steps = estimated_steps(config)
    if math.isfinite(steps) and steps > 0:
        lines.append(f"Roughly {float(f'{steps:.2g}'):,.0f} time steps or more")
    text = expectation(config)
    return lines + ([text] if text else [])


def cells_across(config, box):
    if is_stretched(config["mesh"]):
        xs, ys = grid_lines(config["mesh"])
        return int(min(((xs > box[0]) & (xs < box[2])).sum(), ((ys > box[1]) & (ys < box[3])).sum()))
    return min((box[2] - box[0]) / config["mesh"]["dx"], (box[3] - box[1]) / config["mesh"]["dy"])


def warnings(config):
    """Likely mistakes, most serious first."""
    found = []
    solver, boundaries = config["solver"], config["boundaries"]
    kinds = {side: kind(boundaries[side]) for side in SIDES}
    box, (x0, y0, x1, y1) = solid_box(config), domain(config)
    _, speed, length = reference(config)
    if box:
        if box[2] <= x0 or box[0] >= x1 or box[3] <= y0 or box[1] >= y1:
            found.append("The solid is outside the domain.")
        elif cells_across(config, box) < 8:
            found.append("Fewer than 8 squares across the solid: its shape and force will be rough. Use a finer grid.")
        if config["mesh"]["merge_threshold"] == 0:
            found.append("Cell merging is off: tiny cells at the solid can make the time step very small "
                         "(Advanced: merge cells smaller than 0.5).")
    if solver["type"] == GAS:
        mach = mach_number(config)
        if mach is not None and mach > 1 and "characteristic" in kinds.values():
            found.append("Supersonic flow: use 'far field (supersonic inflow)' on the inflow side.")
        if mach is not None and mach < 1 and "farfield" in kinds.values():
            found.append("Subsonic flow: 'far field (subsonic)' reflects fewer waves.")
        if mach is not None and 0 < mach < 0.1:
            found.append("Very slow gas flow: many steps and inaccurate. The incompressible solver suits it better.")
        if solver["reconstruction"] == "linear" and box and solver["wall_pressure"] == "reflected":
            found.append("2nd order works best with the exact wall pressure (Advanced).")
    else:
        if "inflow" in kinds.values() and "outflow" not in kinds.values():
            found.append("Fluid enters but cannot leave: set one side to outflow.")
        for side, condition in boundaries.items():
            if kind(condition) in ("moving_wall", "inflow"):
                normal = condition["velocity"][0 if side in ("left", "right") else 1]
                inward = normal if side in ("left", "bottom") else -normal
                if kind(condition) == "moving_wall" and normal != 0:
                    found.append(f"{side.capitalize()}: a wall can only move along itself.")
                if kind(condition) == "inflow" and inward <= 0:
                    found.append(f"{side.capitalize()}: this inflow does not point into the domain.")
        if speed == 0:
            found.append("Nothing moves: set an inflow, a moving wall or an initial velocity.")
        reynolds = reynolds_number(config)
        if is_turbulent(config):
            if wall_y_plus(config) > 5:
                found.append("The turbulence model needs y⁺ of about 1 at the walls: use a stretched grid with "
                             f"squares {wall_y_plus(config):.2g} times smaller there.")
            if reynolds < 5000:
                found.append("A flow at this low Reynolds number is usually laminar: no turbulence model is needed.")
        elif speed > 0 and math.isfinite(reynolds) and length / math.sqrt(reynolds) < max(smallest_square(config)):
            found.append("The layer of slow fluid at the walls is thinner than a square: use a finer or "
                         "stretched grid, or a lower Reynolds number.")
    steps = estimated_steps(config)
    if math.isfinite(steps):
        pictures = steps / config["output"]["write_every"]
        if pictures > 500:
            found.append(f"More than {500 if pictures < 1000 else 1000} pictures will be saved: "
                         "save one less often.")
        elif pictures < 2:
            found.append("Only the start and the end will be saved: save a picture more often to see the flow develop.")
    return found
