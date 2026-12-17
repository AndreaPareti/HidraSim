#!/usr/bin/env python3
"""Print Geant4 commands to aim a +z pencil beam at one tower centre.

Examples from the repository root:
  python3 scripts/module_shifts.py 42 --map towers.csv
  python3 scripts/module_shifts.py 37 --map towers.csv --depth 200 --beam 0 0
  python3 scripts/module_shifts.py 39 --map towers.csv --move-beam --horizrot -3 --vertrot 1
"""
import argparse
import csv
import math
from pathlib import Path
import sys


def read_module(path, number):
    with path.open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if int(r["tower_id"]) == number]
    if len(rows) != 1:
        raise ValueError(f"expected one tower_id {number} in {path}, found {len(rows)}")
    x, y, length = (float(rows[0][key]) for key in ("x", "y", "module_z"))
    if not all(map(math.isfinite, (x, y, length))) or length <= 0:
        raise ValueError("invalid module coordinates or length")
    return x, y, length


def project(x, y, length, depth, horizrot, vertrot):
    """World x,y before platform translation. Angles are /tbgeo values in degrees."""
    if not 0 <= depth <= length:
        raise ValueError(f"depth must be between 0 and {length:g} mm")
    # DREMTubesDetectorConstruction places the active module at z = -0.18 mm
    # inside moduleequipped and applies Ry(-horizrot) * Rx(-vertrot).
    z = -0.18 - length / 2 + depth
    rx, ry = math.radians(-vertrot), math.radians(-horizrot)
    rotated_y = math.cos(rx) * y - math.sin(rx) * z
    rotated_z = math.sin(rx) * y + math.cos(rx) * z
    return math.cos(ry) * x + math.sin(ry) * rotated_z, rotated_y


def finite(text):
    value = float(text)
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError("expected a finite number")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("module", type=int, help="tower_id in the map")
    parser.add_argument("--map", type=Path, required=True, metavar="CSV",
                        help="tower CSV file produced by /tbgeo/towermap")
    parser.add_argument("--horizrot", type=finite, default=-2.5, help="/tbgeo/horizrot in degrees (default -2.5)")
    parser.add_argument("--vertrot", type=finite, default=2.5, help="/tbgeo/vertrot in degrees (default +2.5)")
    parser.add_argument("--depth", type=finite, default=0, help="mm along local z from the front face (default 0)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--beam", type=finite, nargs=2, metavar=("X", "Y"), default=(7.5, -7.5),
                       help="fixed world beam coordinates in mm (default 7.5 -7.5 as in the TB2026 cards)")
    group.add_argument("--move-beam", action="store_true", help="keep platform shifts zero and move the GPS point")
    args = parser.parse_args()
    try:
        x, y, length = read_module(args.map, args.module)
        px, py = project(x, y, length, args.depth, args.horizrot, args.vertrot)
    except (OSError, KeyError, TypeError, ValueError, csv.Error) as err:
        parser.error(str(err))

    bx, by = (px, py) if args.move_beam else args.beam
    dx, dy = bx - px, by - py
    # The current leakage counters also receive the shifts inside CalorimeterBoxLV.
    # Side clearance is 250 mm minus a 120 mm offset and 60 mm half-thickness.
    if max(abs(dx), abs(dy)) > 70:
        print("Warning: this shift can put a TB2026 leakage counter outside its mother volume. "
              "Use --move-beam with the leakage counters enabled.", file=sys.stderr)

    print(f"# Tower {args.module}, local centre ({x:g}, {y:g}) mm at depth {args.depth:g} mm")
    print("# Before /run/initialize")
    print(f"/tbgeo/xshift {dx:.12f} mm")
    print(f"/tbgeo/yshift {dy:.12f} mm")
    print(f"/tbgeo/horizrot {args.horizrot:.15g} deg")
    print(f"/tbgeo/vertrot {args.vertrot:.15g} deg")
    print("/run/initialize")
    print("/gps/pos/type Point")
    print(f"/gps/pos/centre {bx:.12f} {by:.12f} -3500 mm")
    print("/gps/direction 0 0 1")


if __name__ == "__main__":
    main()
