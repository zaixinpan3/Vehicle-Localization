"""Build identical leveled scans for map and tracking. Temp products only."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat
from scipy.spatial.transform import Rotation
from locspGeometry import lidar_mounts, road_patch


def prepare(folder, tf_path):
    cfg = json.loads((Path(__file__).resolve().parents[2] / "config/locspCalibration.json").read_text())
    d = loadmat(folder / "sensors.mat")
    h, v, imu = d["hesai"], d["velodyne"], d["imu"]
    t = h[:, 0]
    mid = (t[:-1]+t[1:]) / 2
    buckets = np.searchsorted(mid, v[:, 0])
    vel = np.interp(t, d["speed"][:, 0], d["speed"][:, 1])
    gear_idx = (np.searchsorted(d["gear"][:, 0], t, side="right")-1).clip(0)
    vel *= np.where(d["gear"][gear_idx, 1] == 2, -1, 1)
    body_g = Rotation.from_quat(imu[:, 5:9]).inv().apply([0, 0, 1])
    acc = 9.80665 * (imu[:, 1:4] - body_g)
    # Average all IMU measurements delivered since the last scan. The OS3D
    # arrives in bursts, frequently carrying twenty near-simultaneous packets.
    motion = np.column_stack((acc[:, :2], imu[:, 4]))
    j = np.searchsorted(imu[:, 0], t, side="right")
    start = np.r_[0, j[:-1]]
    sums = np.vstack([np.zeros(3), motion.cumsum(axis=0)])
    rates = (sums[j]-sums[start]) / np.maximum(j-start, 1)[:, None]
    empty = j == start
    rates[empty] = motion[np.maximum(j[empty]-1,0)]
    steer = np.interp(t, d["steer"][:, 0], d["steer"][:, 1]) / cfg["signedSteeringRatio"]
    stamps = np.zeros((len(h), 3))
    fit_count = 0
    hs = np.memmap(folder/"hesai.xyz", "f4", mode="r").reshape(-1, 3)
    vs = np.memmap(folder/"velodyne.xyz", "f4", mode="r").reshape(-1, 3)
    mounts = lidar_mounts(tf_path, cfg)
    hr, ht = mounts["hesai"]
    vr, vt = mounts["velodyne"]
    cuts = np.searchsorted(buckets, np.arange(len(h)+1))
    with (folder/"leveled.xyz").open("wb") as f:
        for k, (stamp, offset, count) in enumerate(h):
            raw = hs[int(offset):int(offset+count)]
            xyz = raw @ hr.T + ht
            fit = road_patch(xyz[::3])
            slope = cfg["roadSlope"] if fit is None else fit[0][:2]
            fit_count += int(fit is not None)
            normal = np.array([-slope[0], -slope[1], 1.])
            tilt = Rotation.align_vectors([[0.,0.,1.]],[normal])[0].as_matrix().astype("f4")
            clouds = [xyz]
            for tv, first, size in v[cuts[k]:cuts[k+1]]:
                points = vs[int(first):int(first+size)] @ vr.T + vt
                dt = tv - stamp
                turn = Rotation.from_rotvec([0,0,rates[k, 2]*dt]).as_matrix().astype("f4")
                points = points @ turn.T
                points[:, 0] += vel[k]*dt
                clouds.append(points)
            leveled = np.concatenate(clouds) @ tilt.T
            x,y,z = leveled.T
            keep = ((abs(x)>2.5)|(abs(y)>1.05)) & (abs(x)<40) & (abs(y)<35) & (z>-.8) & (z<7)
            out = np.ascontiguousarray(leveled[keep], dtype="<f4")
            stamps[k] = [stamp, f.tell()//12, len(out)]
            f.write(out.data)
    savemat(folder/"prepared.mat", dict(scans=stamps, motion=np.column_stack((t,vel,steer,rates)),
            fitCount=fit_count, velodyneFrames=len(v), antennaOffset=d["antennaOffset"],
            insOffset=d["insOffset"], fix=d["fix"], heading=d["heading"], reference=d["reference"]))
    print(folder, len(h), fit_count, "road fits", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("published_tf", type=Path)
    args = parser.parse_args()
    prepare(args.folder, args.published_tf)
