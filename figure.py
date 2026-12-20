#!/usr/bin/env python3

import sys
import os
import random
import statistics
import numpy as np
import matplotlib.pyplot as plt
import argparse
from collections.abc import Sequence
from pathlib import Path

def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="A script is for a generation of figures",
    )

    # Обязательный позиционный аргумент
    parser.add_argument("input", type=Path, help="Adress of the input file")

    # Опциональные аргументы
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        help="Adress of the output file",
    )
    parser.add_argument(
        "-x",
        "--countX",
        type=int,
        help="Count if zeros in axes X",
    )
    parser.add_argument(
        "-y",
        "--countY",
        type=int,
        help="Count if zeros in axes Y",
    )

    return parser.parse_args(argv)


def coord_start(key):
    return int(key.split("_")[0])


def coord_end(key):
    return int(key.split("_")[1])


def read_dict(path, skip_header=False):
    d = {}

    with open(path) as f:
        if skip_header:
            next(f, None)

        for line in f:
            line = line.strip()

            if not line:
                continue

            cols = line.split("\t")

            if len(cols) != 2:
                continue

            key, values = cols

            if key.lower() == "key":
                continue

            d[key] = list(map(float, values.split()))

    return d


def max_coord(*dicts):
    m = 0

    for d in dicts:
        for key in d:
            end = coord_end(key)
            if end > m:
                m = end

    return m


def build_points(data):
    x = []
    y = []

    for key in data:
        for value in data[key]:
            x.append(coord_start(key))
            y.append(value)

    return x, y


def build_mean_line(data):
    x = []
    y = []

    for key in sorted(data.keys(), key=coord_start):
        values = data[key]

        if not values:
            continue

        x.append(coord_start(key))
        y.append(statistics.mean(values))

    return x, y


def build_fdr_stars(data,xx):
    x = []
    y = []

    for key in sorted(data.keys(), key=coord_start):
        for value in data[key]:

            if value < 0.001:
                x.append(coord_start(key))
                y.append(30+3*xx+3*xx/4)

            if value < 0.01:
                x.append(coord_start(key))
                y.append(30+3*xx+xx/2)

            if value < 0.1:
                x.append(coord_start(key))
                y.append(30+3*xx+xx/4)

    return x, y

args = parse_args()
inp=args.input
out=args.output
cx=args.countX
cy=args.countY
print(inp, '  ', out, '  ', str(cx), '  ', str(cy))


M_file = sys.argv[1]
P_file = sys.argv[2]
FDR_file = sys.argv[3]
OUT = sys.argv[4]
length = int(sys.argv[5])
name="window_"+sys.argv[5]+"."+sys.argv[6]

os.makedirs(OUT, exist_ok=True)

dM = read_dict(M_file)
ddM = {}
ddP = {}
for key in dM:
    ddM[key] = [ x*150/length for x in dM[key] ]
dP = read_dict(P_file)
for key in dP:
    ddP[key] = [ x*150/length for x in dP[key] ]
dFDR = read_dict(FDR_file, skip_header=True)

xM, yM = build_points(ddM)
xP, yP = build_points(ddP)

xM_mean, yM_mean = build_mean_line(ddM)
xP_mean, yP_mean = build_mean_line(ddP)

xFDR, yFDR = build_fdr_stars(dFDR,10)

max_x = max_coord(ddM, ddP, dFDR)

random.seed(42)

xM_jitter = [x + random.uniform(-1*length/2, length/2) for x in xM]
yM_jitter = [y + random.uniform(-0.5, 0.5) for y in yM]

xP_jitter = [x + random.uniform(-1*length/2, length/2) for x in xP]
yP_jitter = [y + random.uniform(-0.5, 0.5) for y in yP]


fig, ax = plt.subplots(figsize=(70, 10))


# individual points

ax.scatter(
    xM_jitter,
    yM_jitter,
    s=1,
    alpha=1,
    c="red",
    marker=".",
    linewidths=0.5,
    label="M samples"
)

ax.scatter(
    xP_jitter,
    yP_jitter,
    s=1,
    alpha=1,
    c="blue",
    marker=".",
    linewidths=0.5,
    label="P samples"
)


# mean lines

ax.plot(
    xM_mean,
    yM_mean,
    color="red",
    linewidth=0.5,
    label="M mean"
)

ax.plot(
    xP_mean,
    yP_mean,
    color="blue",
    linewidth=0.5,
    label="P mean"
)


# q-value stars

ax.plot(
    xFDR,
    yFDR,
    "k*",
    markersize=8,
    label="q-value"
)


ax.axhline(
    60,
    linestyle="--",
    color="black"
)

ax.axhline(
    70,
    linestyle="--",
    color="black"
)


ax.set_title("CNV profile: individual samples + mean coverage + q-value")
ax.set_xlabel("Genomic coordinate")
ax.set_ylabel("Coverage in window")

ax.set_xlim(0, 50)
ax.set_ylim(20, 70)

ax.set_yticks([
    0,
    14,
    28,
    42,
    56,
    70
])

ax.set_yticklabels([
    "0",
    "14",
    "28",
    "42",
    "56",
    "70",
])
ax.set_xticks(
    np.arange(0, max_x + 100000, 100000)
)
ax.ticklabel_format(axis="x", style="sci", scilimits=(6, 6))
ax.grid(True, which="both", linestyle=":")
ax.legend(
    loc="upper right",
    markerscale=1
    )

plt.tight_layout()

out_file = os.path.join(OUT, name+".png")

plt.savefig(
    out_file,
    dpi=300
)

plt.close()

print(f"Saved: {out_file}")
