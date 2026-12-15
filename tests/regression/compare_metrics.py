#!/usr/bin/env python3
"""Compare validation/*_metrics.csv against a committed baseline.

usage: compare_metrics.py --baseline DIR --current DIR [--rtol 1e-6] [--atol 1e-12]
       compare_metrics.py --baseline DIR --current DIR --update   # refresh the baseline

Rows are matched on their first column (an occurrence counter disambiguates
repeated keys). Numeric cells must agree within rtol/atol; other cells exactly.
Exit status 1 on any difference, missing file/row/column, or extra row.
"""
import argparse
import csv
import math
import pathlib
import shutil
import sys


def load(path):
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    header, body = rows[0], rows[1:]
    seen, table = {}, {}
    for row in body:
        k = row[0] if row else ""
        n = seen.get(k, 0)
        seen[k] = n + 1
        table[(k, n)] = dict(zip(header, row))
    return header, table


def number(text):
    try:
        return float(text)
    except ValueError:
        return None


def same(a, b, rtol, atol):
    x, y = number(a), number(b)
    if x is None or y is None:
        return a == b
    if math.isnan(x) and math.isnan(y):
        return True
    return math.isclose(x, y, rel_tol=rtol, abs_tol=atol)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", required=True, type=pathlib.Path)
    parser.add_argument("--current", required=True, type=pathlib.Path)
    parser.add_argument("--rtol", type=float, default=1e-6)
    parser.add_argument("--atol", type=float, default=1e-12)
    parser.add_argument("--update", action="store_true")
    args = parser.parse_args()

    if args.update:
        args.baseline.mkdir(parents=True, exist_ok=True)
        for path in sorted(args.current.glob("*metrics.csv")):
            shutil.copyfile(path, args.baseline / path.name)
        print(f"baseline refreshed from {args.current}")
        return 0

    problems, compared = [], 0
    for base_path in sorted(args.baseline.glob("*metrics.csv")):
        cur_path = args.current / base_path.name
        if not cur_path.exists():
            problems.append(f"{base_path.name}: missing in current results")
            continue
        base_header, base = load(base_path)
        cur_header, cur = load(cur_path)
        if base_header != cur_header:
            problems.append(f"{base_path.name}: columns changed {base_header} -> {cur_header}")
            continue
        for key in base.keys() | cur.keys():
            if key not in cur:
                problems.append(f"{base_path.name}: row {key[0]!r} disappeared")
            elif key not in base:
                problems.append(f"{base_path.name}: new row {key[0]!r} (refresh the baseline if intended)")
            else:
                for column in base_header:
                    compared += 1
                    if not same(base[key].get(column, ""), cur[key].get(column, ""), args.rtol, args.atol):
                        problems.append(
                            f"{base_path.name}: row {key[0]!r} column {column!r}: "
                            f"baseline {base[key][column]} -> current {cur[key][column]}")
    if problems:
        print(f"{len(problems)} difference(s):")
        print("\n".join("  " + p for p in problems[:200]))
        return 1
    print(f"ok: {compared} cells compared against {args.baseline}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
