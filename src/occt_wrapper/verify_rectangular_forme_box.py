"""Verify both rectangular STEP exports of Forme-Box. Run with FreeCAD Python."""
import math
import sys
import time

import FreeCAD
import Part


def verify(path, by_layer):
    start = time.perf_counter()
    shape = Part.read(path)
    solids = sorted(shape.Solids, key=lambda solid: solid.BoundBox.ZMax)
    print(path, "load_s", time.perf_counter() - start, "solids", len(solids), flush=True)
    assert len(solids) == (15 if by_layer else 1)
    assert shape.isValid() and all(solid.isClosed() for solid in solids)
    box = shape.BoundBox
    for actual, expected in zip((box.XLength, box.YLength, box.ZLength), (39.866, 39.866, 3.1)):
        assert math.isclose(actual, expected, abs_tol=.001), box
    # Independent reference (docs/reference/rectangular_reference.py): GEOS
    # union of the source XY rectangles and of their mitred or bevelled joints,
    # times the distance between consecutive print planes, summed over all layers.
    assert math.isclose(shape.Volume, 4149.90815, abs_tol=.005), shape.Volume
    if by_layer:
        for i, solid in enumerate(solids):
            height = .30 if i == 0 else .20
            assert math.isclose(solid.BoundBox.ZLength, height, abs_tol=1e-5)
        assert math.isclose(solids[10].Volume, 188.48353, abs_tol=.002)
    honeycomb = solids[6] if by_layer else solids[0]
    assert honeycomb.isInside(FreeCAD.Vector(149, 125, 1.4), 1e-6, False)
    assert not honeycomb.isInside(FreeCAD.Vector(150, 125, 1.4), 1e-6, False)
    print("valid", "volume", shape.Volume, "faces", len(shape.Faces), "total_s", time.perf_counter()-start, flush=True)


if __name__ == "__main__":
    verify(sys.argv[1], False)
    verify(sys.argv[2], True)
