"""Estimate LOCSP road height, curb step noise floor and steering scale on CR1."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from locspGeometry import lidar_mounts, road_patch


def calibrate(folder, tf_path):
    if folder.name != "CR1":
        raise ValueError("Calibration uses CR1 only.")
    data = loadmat(folder / "sensors.mat")
    frozen = json.loads((Path(__file__).resolve().parents[2] / "config/locspCalibration.json").read_text())
    hr, ht = lidar_mounts(tf_path, frozen)["hesai"]
    imu = data["imu"]
    speed = np.interp(imu[:, 0], *data["speed"].T)
    steer = np.interp(imu[:, 0], *data["steer"].T)
    turn = np.arctan2(2.588 * imu[:, 4], np.maximum(speed, .01))
    turning = (speed > 3) & (np.abs(imu[:, 4]) > .08) & (np.abs(steer) > .5)
    ratios = steer[turning] / turn[turning]
    elevations, noise = [], []
    with (folder / "hesai.xyz").open("rb") as f:
        for _, offset, count in data["hesai"][::35]:
            f.seek(12 * int(offset))
            p = np.fromfile(f, dtype="<f4", count=3 * int(count)).reshape(-1, 3)
            fit = road_patch(p @ hr.T + ht)
            if fit is not None:
                plane, mad = fit
                elevations.append(plane)
                noise.append(mad)
    if len(elevations) < 10 or len(ratios) < 20:
        raise ValueError("Insufficient road patches or moving turns for LOCSP calibration.")
    return dict(calibrationRoute="CR1", roadPatches=len(elevations), turningSamples=len(ratios),
                groundHeightM=round(float(np.median(elevations, axis=0)[2]), 3),
                roadSlope=np.median(elevations, axis=0)[:2].tolist(),
                roadResidualMadM=float(np.median(noise)),
                curbStepMinM=round(max(.035, 6 * float(np.quantile(noise, .9))), 3),
                signedSteeringRatio=round(float(np.median(ratios)), 2),
                positionStdM=round(float(np.median(np.sqrt(data["fix"][data["fix"][:,4]>=0,5:].max(axis=1)))),3),
                steeringRatioQuartiles=np.quantile(ratios,[.25,.75]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("published_tf", type=Path)
    args = parser.parse_args()
    print(json.dumps(calibrate(args.folder, args.published_tf), indent=2))
