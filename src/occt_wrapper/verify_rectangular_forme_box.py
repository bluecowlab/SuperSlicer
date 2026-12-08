"""Verify the rectangular STEP exports of Forme-Box. Run with FreeCAD Python.

Arguments: the object and layer exports with nominal widths, then optionally
the object and layer exports with equivalent widths."""
import math
import sys
import time

import FreeCAD
import Part


# Independent references (docs/reference/rectangular_reference.py): GEOS
# union of the source XY rectangles and of their mitred or bevelled joints,
# times the distance between consecutive print planes, summed over all layers.
# Holes smaller than the square of the narrowest bead are filled. Equivalent
# widths (--equivalent) also close the gaps narrower than 1 µm.
NOMINAL = {"width": 39.866, "volume": 4153.98470, "layer_11": 188.51297}
EQUIVALENT = {"width": 39.8231, "volume": 4117.96175, "layer_11": 246.01575}


def verify(path, by_layer, expected=NOMINAL):
    start = time.perf_counter()
    shape = Part.read(path)
    solids = sorted(shape.Solids, key=lambda solid: solid.BoundBox.ZMax)
    print(path, "load_s", time.perf_counter() - start, "solids", len(solids), flush=True)
    assert len(solids) == (15 if by_layer else 1)
    assert shape.isValid() and all(solid.isClosed() for solid in solids)
    box = shape.BoundBox
    width = expected["width"]
    for actual, size in zip((box.XLength, box.YLength, box.ZLength), (width, width, 3.1)):
        assert math.isclose(actual, size, abs_tol=.001), box
    assert math.isclose(shape.Volume, expected["volume"], abs_tol=.005), shape.Volume
    if by_layer:
        for i, solid in enumerate(solids):
            height = .30 if i == 0 else .20
            assert math.isclose(solid.BoundBox.ZLength, height, abs_tol=1e-5)
        assert math.isclose(solids[10].Volume, expected["layer_11"], abs_tol=.002), solids[10].Volume
    honeycomb = solids[6] if by_layer else solids[0]
    assert honeycomb.isInside(FreeCAD.Vector(149, 125, 1.4), 1e-6, False)
    assert not honeycomb.isInside(FreeCAD.Vector(150, 125, 1.4), 1e-6, False)
    print("valid", "volume", shape.Volume, "faces", len(shape.Faces), "total_s", time.perf_counter()-start, flush=True)


if __name__ == "__main__":
    verify(sys.argv[1], False)
    verify(sys.argv[2], True)
    if len(sys.argv) > 4:
        verify(sys.argv[3], False, EQUIVALENT)
        verify(sys.argv[4], True, EQUIVALENT)
