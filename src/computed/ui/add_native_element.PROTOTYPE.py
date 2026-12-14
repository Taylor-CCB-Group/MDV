"""PROTOTYPE, wipe me: add laicpmsi_native (5x5 block mean of laicpmsi_processed, placed with a 5x scale) to a COPY of a Leap034 store. Run with spatialdata 0.8; never on a store you keep."""
import sys
import numpy as np
import spatialdata as sd
from spatialdata.models import Image2DModel
from spatialdata.transformations import Scale, get_transformation

path = sys.argv[1]
sdata = sd.read_zarr(path, selection=("images",))
src = sdata.images["laicpmsi_processed"]
l0 = src["scale0"]["image"] if hasattr(src, "keys") and "scale0" in src else src
arr = np.asarray(l0.values, dtype=np.float32)
print("source", arr.shape, get_transformation(src, "global"))
c, h, w = arr.shape
f = 5
H, W = h // f, w // f
blocks = arr[:, : H * f, : W * f].reshape(c, H, f, W, f).mean(axis=(2, 4)).astype(np.float32)
print("native", blocks.shape, "nonzero px", int((blocks != 0).any(axis=0).sum()), "of", H * W)
img = Image2DModel.parse(
    blocks,
    dims=("c", "y", "x"),
    c_coords=list(l0.coords["c"].values),
    transformations={"global": Scale([f, f], axes=("y", "x"))},
    scale_factors=[2, 2, 2],
    chunks=(c, 256, 256),
)
sdata_full = sd.read_zarr(path)
sdata_full.images["laicpmsi_native"] = img
sdata_full.write_element("laicpmsi_native")
sdata_full.write_consolidated_metadata()
print("written")
