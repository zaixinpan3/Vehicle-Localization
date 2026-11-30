"""Stream one published LOCSP ZIP into temporary, timestamped replay inputs.

Run with uv run --with rosbags --with scipy --with pyproj --with numpy.
Point arrays are float32 sensor-frame XYZ. All topics use bag receipt time
because the Pandar header uses a different epoch. Preserve native streams.
"""
import argparse
import json
from collections import defaultdict
from contextlib import ExitStack
from io import BytesIO
from pathlib import Path
from struct import unpack
from zipfile import ZipFile

import numpy as np
from pyproj import Transformer
from rosbags.rosbag1.reader import Header
from rosbags.typesys import Stores, get_typestore, get_types_from_msg
from rosbags.typesys.msg import normalize_msgtype
from scipy.io import savemat

LIDARS = {"/hesai/pandar": "hesai", "/velodyne_points": "velodyne"}
TOPICS = {"/can/steering": "steer", "/can/speed": "speed", "/can/prnd": "gear",
          "/imu_os3d/imu": "imu", "/sept/fix": "fix", "/sept/time_reference": "receiverClock", "/sept/heading": "heading",
          "/novatel/oem7/inspva": "reference", **LIDARS}
# Fixed ENU origin shared across routes.
ENU = Transformer.from_pipeline(
    "+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad "
    "+step +proj=cart +ellps=WGS84 +step +proj=topocentric +ellps=WGS84 "
    "+lat_0=50.60775 +lon_0=3.13786 +h_0=85")


def record(stream):
    header = Header.read(stream)
    size, = unpack("<I", stream.read(4))
    return header, stream.read(size)


def quaternion(q):
    return [q.x, q.y, q.z, q.w]


def values(name, msg):
    if name == "receiverClock":
        return [msg.header.stamp.sec + msg.header.stamp.nanosec * 1e-9,
                msg.time_ref.sec + msg.time_ref.nanosec * 1e-9, msg.header.seq]
    if name == "speed":
        return [msg.speed / 3.6]
    if name == "steer":
        return [np.deg2rad(msg.angle)]
    if name == "gear":
        return [msg.prnd_enable]
    if name == "imu":
        a, g = msg.linear_acceleration, msg.angular_velocity
        return [a.x, a.y, a.z, g.z, *quaternion(msg.orientation)]
    if name == "reference":
        return [*ENU.transform(msg.longitude, msg.latitude, msg.height),
                np.deg2rad(90 - msg.azimuth), msg.status.status,
                msg.east_velocity, msg.north_velocity]
    if name == "fix":
        return [*ENU.transform(msg.longitude, msg.latitude, msg.altitude),
                msg.status.status, msg.position_covariance[0], msg.position_covariance[4]]
    return quaternion(msg.quaternion)


def write_cloud(msg, stream):
    fields = {f.name: f for f in msg.fields}
    assert all(fields[k].datatype == 7 for k in "xyz")
    dtype = np.dtype({"names": list("xyz"), "formats": [">f4" if msg.is_bigendian else "<f4"] * 3,
                      "offsets": [fields[k].offset for k in "xyz"], "itemsize": msg.point_step})
    cloud = np.ndarray((msg.height, msg.width), dtype=dtype, buffer=msg.data,
                       strides=(msg.row_step, msg.point_step))
    xyz = np.column_stack([cloud[k].ravel() for k in "xyz"])
    # A conservative sensor-frame envelope precedes calibrated body-frame cropping.
    keep = np.isfinite(xyz).all(axis=1) & (np.max(np.abs(xyz), axis=1) <= 52)
    result = np.ascontiguousarray(xyz[keep], dtype="<f4")
    first = stream.tell() // 12
    stream.write(result.data)
    return [first, len(result)]


def extract(archive, output):
    output.mkdir(exist_ok=True, parents=True)
    tf = {x["child"]: x for x in json.loads((archive.parent / "tf_static_locsp.json").read_text())}
    store = get_typestore(Stores.ROS1_NOETIC)
    conn, rows = {}, defaultdict(list)
    with ExitStack() as stack:
        files = {n: stack.enter_context((output / (n + ".xyz")).open("wb")) for n in LIDARS.values()}
        z = stack.enter_context(ZipFile(archive))
        member, = [i for i in z.infolist() if i.filename.endswith(".bag")]
        bag = stack.enter_context(z.open(member))
        assert bag.readline() == b"#ROSBAG V2.0\n"
        while bag.tell() < member.file_size:
            head, chunk = record(bag)
            if head["op"] != b"\x05":
                continue
            assert head["compression"] == b"none"
            s = BytesIO(chunk)
            while s.tell() < len(chunk):
                h, data = record(s)
                i, = unpack("<I", h["conn"])
                if h["op"] == b"\x07":
                    topic = h["topic"].decode()
                    if topic in TOPICS:
                        d = Header.read(BytesIO(len(data).to_bytes(4, "little") + data))
                        typ = normalize_msgtype(d["type"].decode())
                        store.register(get_types_from_msg(d["message_definition"].decode(errors="replace"), typ))
                        conn[i] = TOPICS[topic], typ
                    continue
                if i not in conn:
                    continue
                name, typ = conn[i]
                sec, ns = unpack("<II", h["time"])
                msg = store.deserialize_ros1(data, typ)
                row = write_cloud(msg, files[name]) if name in files else values(name, msg)
                rows[name].append([sec + ns * 1e-9, *row])
    arrays = {k: np.asarray(sorted(v, key=lambda row: row[0])) for k, v in rows.items()}
    for name in TOPICS.values():
        arrays.setdefault(name, np.empty((0, 0)))
    arrays["antennaOffset"] = tf["antenne_frame"]["translation"]
    arrays["insOffset"] = tf["novatel_frame"]["translation"]
    tmp = output / "sensors.tmp.mat"
    savemat(tmp, arrays)
    tmp.replace(output / "sensors.mat")
    print(archive.stem, {k: len(v) for k, v in rows.items()}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.archive, args.output)
