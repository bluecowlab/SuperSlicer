"""Check that a STEP export reads back as valid closed solids. Run with FreeCAD Python.

Arguments: the STEP file, then the number of solids expected."""
import sys
import time

import FreeCAD  # noqa: F401  Makes Part importable
import Part


def verify(path, count):
    start = time.perf_counter()
    shape = Part.read(path)
    solids = shape.Solids
    print(path, "load_s", time.perf_counter() - start, "solids", len(solids), flush=True)
    assert len(solids) == count, len(solids)
    for i, solid in enumerate(solids):
        assert solid.isClosed(), i
        assert solid.isValid(), (i, sum(not f.isValid() for f in solid.Faces))
    print("valid", "volume", shape.Volume, "faces", len(shape.Faces), flush=True)


if __name__ == "__main__":
    verify(sys.argv[1], int(sys.argv[2]))
