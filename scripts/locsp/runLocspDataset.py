"""Replay the seven LOCSP routes with frozen CR1 calibration and one metric table.

Requires the MATLAB project dependencies plus rosbags, scipy, numpy and pyproj.
Raw downloads persist. Each run creates its own temporary feature/map workspace.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from downloadLocsp import download
from extractLocsp import extract
from prepareLocspReplay import prepare


def quote_matlab(path):
    return "'" + str(path).replace("'", "''") + "'"


def matlab(command):
    project = Path(__file__).resolve().parents[2]
    subprocess.run(["matlab", "-singleCompThread", "-batch", "setupVehicleLocalization;" + command],
                   cwd=project, check=True)


def run(raw, scratch, report, workers):
    if workers < 1:
        raise ValueError("workers must be positive")
    download(raw)
    scratch.mkdir(parents=True, exist_ok=True)
    rows = []
    with TemporaryDirectory(prefix="locsp-", dir=scratch) as temp:
        root = Path(temp).resolve()
        for i in range(1, 8):
            route = root / f"CR{i}"
            extract(raw / f"CR{i}.zip", route)
            prepare(route, raw/"tf_static_locsp.json")
            with ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(lambda j: matlab(f"buildLocspFeatures({quote_matlab(route)},{j},{workers})"),
                              range(1, workers+1)))
            # Intermediate XYZ can be regenerated losslessly from the release.
            for path in route.glob("*.xyz"):
                path.unlink()
            for test in ([1, 2] if i == 2 else [i] if i > 2 else []):
                matlab(f"runLocspTrial({quote_matlab(root)},{test})")
                with (root / f"CR{test}" / "metrics.csv").open() as f:
                    rows.extend(csv.DictReader(f))
                report.parent.mkdir(parents=True, exist_ok=True)
                temp_report = report.with_suffix(".tmp.csv")
                with temp_report.open("w", newline="") as f:
                    table = csv.DictWriter(f, fieldnames=rows[0].keys())
                    table.writeheader()
                    table.writerows(rows)
                temp_report.replace(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.raw, args.scratch, args.report, args.workers)
