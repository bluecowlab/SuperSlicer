"""Run with FreeCAD's Python. Check the serialized STEP against analytic references."""
import math
import sys
import time
import FreeCAD
import Part

begin = time.perf_counter()


def log(*items):
    print(round(time.perf_counter() - begin, 2), *items, flush=True)


log("reading", sys.argv[1])
shape = Part.read(sys.argv[1])
solids = shape.Solids
log("loaded", len(solids))
assert len(solids) == 1
solid = solids[0]
assert solid.isClosed() and shape.isValid()
box = shape.BoundBox
for actual, expected in zip((box.XLength, box.YLength, box.ZLength), (39.866, 39.866, 3.1)):
    assert math.isclose(actual, expected, abs_tol=0.001)
volume = solid.Volume
log("valid, closed", box, volume)
# Union of analytic sections integrated in XY, including the bridge overlap.
assert math.isclose(volume, 3915.02, rel_tol=0.001)
# Material and void well away from boundaries, on the repeated honeycomb
# and inside the joint between layer 10 and the round bridge on layer 11.
for z in (1.4, 2.0):
    # Layer 11 may occupy some voids on layer 10. Test the void only on 7.
    assert solid.isInside(FreeCAD.Vector(149, 125, z), 1e-6, False)
assert not solid.isInside(FreeCAD.Vector(150, 125, 1.4), 1e-6, False)
assert solid.isInside(FreeCAD.Vector(151.1462325, 125.48422994, 2.01561), 1e-6, False)
log("material and void checks passed")
