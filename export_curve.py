import argparse

import numpy as np

from panel_method import naca4


def curve(code, chord, points=200, closed=False):
    xy = chord * naca4(code, points, closed)[::-1]
    return np.c_[xy, np.zeros(len(xy))]


def solidworks(xyz):
    return "".join(f"{x:.6f}\t{y:.6f}\t{z:.6f}\n" for x, y, z in xyz + 0.0)


def designmodeler(xyz):
    return "".join(f"1 {i} {x:.6f} {y:.6f} {z:.6f}\n" for i, (x, y, z) in enumerate(xyz + 0.0, 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("section")
    parser.add_argument("chord_mm", type=float)
    parser.add_argument("file")
    parser.add_argument("--points", type=int, default=200)
    parser.add_argument("--closed", action="store_true")
    parser.add_argument("--ansys", action="store_true")
    args = parser.parse_args()
    xyz = curve(args.section, args.chord_mm, args.points, args.closed)
    with open(args.file, "w") as out:
        out.write((designmodeler if args.ansys else solidworks)(xyz))
    print(f"NACA {args.section}, {args.chord_mm:g} mm, {len(xyz)} points, {args.file}")
