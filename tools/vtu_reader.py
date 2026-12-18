"""Minimal reader for the ASCII .vtu files written by cfd_playground (standard library only)."""

import xml.etree.ElementTree as ET


def read_vtu(path):
    """Return (points, polygons, fields): points as [(x, y)], polygons as lists of
    point indices, and fields as {name: list of per-cell values (tuples for vectors)}."""
    piece = ET.parse(path).getroot().find("UnstructuredGrid/Piece")

    def array(parent, name=None):
        for da in parent.iter("DataArray"):
            if name is None or da.get("Name") == name:
                return da
        raise ValueError(f"{path}: missing DataArray {name}")

    def values(da):
        kind = float if da.get("type", "").startswith("Float") else int
        return [kind(v) for v in da.text.split()]

    coords = values(array(piece.find("Points")))
    points = [(coords[i], coords[i + 1]) for i in range(0, len(coords), 3)]
    cells = piece.find("Cells")
    conn, offsets = values(array(cells, "connectivity")), values(array(cells, "offsets"))
    polygons, start = [], 0
    for end in offsets:
        polygons.append(conn[start:end])
        start = end
    fields = {}
    for da in piece.find("CellData").iter("DataArray"):
        v, n = values(da), int(da.get("NumberOfComponents", "1"))
        fields[da.get("Name")] = v if n == 1 else [tuple(v[i:i + n]) for i in range(0, len(v), n)]
    return points, polygons, fields


def polygon_area(points, polygon):
    """Signed (shoelace) area of a polygon given by point indices."""
    a = 0.0
    for k, i in enumerate(polygon):
        j = polygon[(k + 1) % len(polygon)]
        a += points[i][0] * points[j][1] - points[j][0] * points[i][1]
    return 0.5 * a
