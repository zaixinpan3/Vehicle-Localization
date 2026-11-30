"""Road support in the LOCSP Hesai frame and deterministic tilt estimation."""
import json

import numpy as np
from scipy.spatial.transform import Rotation


def lidar_mounts(tf_path, config):
    frames = {row["child"]: row for row in json.loads(tf_path.read_text())}
    result = {}
    for name in ("hesai", "velodyne"):
        frame = frames[name + "_frame"]
        axes = np.asarray(config[name + "DriverToMount"])
        assert np.array_equal(axes.T @ axes, np.eye(3)) and np.linalg.det(axes) == 1
        rot = Rotation.from_quat(frame["rotation"]).as_matrix() @ axes
        result[name] = rot.astype("f4"), np.asarray(frame["translation"], dtype="f4")
    return result


def road_patch(p):
    selected = (p[:, 0] > 3) & (p[:, 0] < 11) & (abs(p[:, 1]) < 2.4) & (abs(p[:, 2]) < .35)
    patch = p[selected]
    if len(patch) < 60:
        return None
    # Lower returns in each road cell avoid fitting vehicle roofs or curb tops.
    ids = np.floor((patch[:, 0]-3)*2).astype(int)*10 + np.floor((patch[:, 1]+2.4)*2).astype(int)
    low = np.full(160, np.inf)
    np.minimum.at(low, ids, patch[:, 2])
    keep = patch[:, 2] <= low[ids] + .045
    patch = patch[keep]
    if len(np.unique(ids[keep])) < 15:
        return None
    design = np.column_stack((patch[:, :2], np.ones(len(patch))))
    z = patch[:, 2]
    for _ in range(3):
        plane = np.linalg.lstsq(design, z, rcond=None)[0]
        residual = z - design @ plane
        keep = abs(residual) <= max(.02, np.quantile(abs(residual), .85))
        design, z = design[keep], z[keep]
    if max(abs(plane[:2])) > .15 or abs(plane[2]) > .4:
        return None
    return plane, np.median(abs(residual - np.median(residual)))
