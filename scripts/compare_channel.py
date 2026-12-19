"""将 lbm_solver 的周期通道统计与 Lee & Moser Re_tau 180 DNS 对照。"""

import argparse
from bisect import bisect_left
import math
from pathlib import Path
import sys


def read_dns(path, count):
    rows = []
    for line in path.read_text(encoding="ascii").splitlines():
        line = line.split("%", 1)[0].strip()
        if not line:
            continue
        row = list(map(float, line.split()))
        if len(row) != count or not all(map(math.isfinite, row)):
            raise ValueError(f"Invalid DNS record in {path}")
        if rows and row[0] <= rows[-1][0]:
            raise ValueError("DNS y/delta coordinates must be increasing")
        rows.append(row)
    if len(rows) != 96 or not math.isclose(rows[-1][1] / rows[-1][0], 182.088, rel_tol=1e-4):
        raise ValueError("Expected Lee & Moser Re_tau 180 profiles")
    return rows


def interpolate(rows, y):
    # 参考数据不含中心线；超出数据范围时不做外推。
    i = bisect_left([r[0] for r in rows], y)
    if i == 0 or i == len(rows):
        raise ValueError(f"y/h={y} outside DNS sample range")
    a, b = rows[i-1], rows[i]
    f = (y-a[0])/(b[0]-a[0])
    return [x+f*(z-x) for x, z in zip(a, b)]


def read_profile(lines):
    planes = []
    samples = None
    for line in lines:
        if line.startswith("channelSamples="):
            if samples is not None:
                raise ValueError("Provide one solver run at a time")
            samples = dict(token.split("=", 1) for token in line.split())
        elif line.startswith("channelPlane "):
            row = list(map(float, line.split()[1:]))
            if len(row) != 7 or not all(map(math.isfinite, row)):
                raise ValueError("Invalid channelPlane record")
            planes.append(row)
    if not planes or not samples or len(planes) % 2:
        raise ValueError("Expected channelStart statistics and an even number of fluid planes")
    for i, row in enumerate(planes):
        if not math.isclose(row[0], (2*i+1)/len(planes), rel_tol=1e-8):
            raise ValueError("Missing or unordered channel planes")
    return samples, planes


def compare(lines, directory):
    mean = read_dns(directory / "LM_Channel_0180_mean_prof.dat", 6)
    fluct = read_dns(directory / "LM_Channel_0180_vel_fluc_prof.dat", 9)
    samples, planes = read_profile(lines)
    print("ReTau:", samples["ReTau"], "DNS: 182.088", "samples:", samples["channelSamples"])
    print("y/h    U+      DNS     rmsU+   DNS     rmsV+   DNS     rmsW+   DNS     -uv+    DNS")
    diff2 = [0.0]*5
    ref2 = [0.0]*5
    half = len(planes)//2
    for i in range(half):
        a, b = planes[i], planes[-1-i]
        y = a[0]
        # 两个半通道各自去均值；上壁向内法向相反，协方差须翻转符号。
        model = [(a[2]+b[2])/2]
        model.extend(math.sqrt((a[j]**2+b[j]**2)/2) for j in (3, 4, 5))
        model.append((a[6]-b[6])/2)
        variances = interpolate(fluct, y)
        reference = [interpolate(mean, y)[2]]
        reference.extend(math.sqrt(v) for v in variances[2:5])
        reference.append(-variances[5])
        for j, (m, r) in enumerate(zip(model, reference)):
            diff2[j] += (m-r)**2
            ref2[j] += r*r
        print(f"{y:.4f}", " ".join(f"{m:7.3f} {r:7.3f}" for m, r in zip(model, reference)))
    print("Relative L2 by column (U+, rmsU+, rmsV+, rmsW+, -uv+):",
          " ".join(f"{math.sqrt(e/r):.2%}" for e, r in zip(diff2, ref2)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dns_directory", type=Path)
    args = parser.parse_args()
    try:
        compare(sys.stdin, args.dns_directory)
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))
