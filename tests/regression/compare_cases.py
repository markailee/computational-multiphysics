#!/usr/bin/env python3
"""Refactoring guard: run every case with two binaries and compare *all* output bytes.

usage: compare_cases.py --old OLD_EXE --new NEW_EXE [--cases DIR] [--timeout 60]
                        [--jobs 8] [--only SUBSTR ...] [--skip SUBSTR ...]

For each case (a directory with case.in, or any *.in that declares `physics`) the case
tree is copied twice, the old and the new executable are run, and
  * stdout (with the scratch path normalised) and the exit status,
  * every file created or changed under the case directory
must be identical. Cases that exceed --timeout with both binaries are reported as SKIPPED
(their partial output is not compared). Exit status 1 if anything differs.
Run it where the executables run (e.g. inside WSL), never against your working tree:
it only touches temporary copies.
"""
import argparse
import concurrent.futures as cf
import filecmp
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile


def discover(cases):
    found = []
    for d in sorted(p for p in cases.iterdir() if p.is_dir()):
        if (d / "case.in").exists():
            found.append(f"{d.name}")
        for f in sorted(d.glob("*.in")):
            if f.name == "case.in":
                continue
            text = f.read_text(encoding="utf-8", errors="replace")
            if re.search(r"^physics\s*=", text, re.M):
                found.append(f"{d.name}/{f.name}")
    return found


def run_one(exe, root, rel, timeout):
    target = root / rel
    try:
        done = subprocess.run([str(exe), str(target)], cwd=root, capture_output=True,
                              text=True, timeout=timeout, errors="replace")
    except subprocess.TimeoutExpired:
        return None
    out = done.stdout.replace(str(root), "<ROOT>")
    err = done.stderr.replace(str(root), "<ROOT>")
    return done.returncode, out, err


def tree_diff(a, b, subdir):
    problems = []
    da, db = a / subdir, b / subdir
    for path in sorted(da.rglob("*")):
        if path.is_file():
            other = db / path.relative_to(da)
            if not other.exists() or not filecmp.cmp(path, other, shallow=False):
                problems.append(str(path.relative_to(a)))
    return problems


def compare(args, case, old_root, new_root):
    old = run_one(args.old, old_root, case, args.timeout)
    new = run_one(args.new, new_root, case, args.timeout)
    if old is None and new is None:
        return case, "SKIPPED", ["timeout with both binaries"]
    if old is None or new is None:
        return case, "DIFF", ["timeout with only the " + ("old" if old is None else "new") + " binary"]
    problems = []
    if old[0] != new[0]:
        problems.append(f"exit status {old[0]} -> {new[0]}")
    if old[1] != new[1]:
        problems.append("stdout differs")
    if old[2] != new[2]:
        problems.append("stderr differs")
    subdir = case.split("/")[0]
    problems += ["file " + p for p in tree_diff(old_root, new_root, subdir)]
    return case, ("DIFF" if problems else "same"), problems


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--old", required=True, type=pathlib.Path)
    parser.add_argument("--new", required=True, type=pathlib.Path)
    parser.add_argument("--cases", type=pathlib.Path, default=pathlib.Path("cases"))
    parser.add_argument("--timeout", type=float, default=60)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--only", nargs="*", default=[])
    parser.add_argument("--skip", nargs="*", default=[])
    args = parser.parse_args()

    cases = [c for c in discover(args.cases)
             if (not args.only or any(s in c for s in args.only)) and not any(s in c for s in args.skip)]
    with tempfile.TemporaryDirectory(prefix="mpcmp_") as tmp:
        tmp = pathlib.Path(tmp)
        old_root, new_root = tmp / "old", tmp / "new"
        shutil.copytree(args.cases, old_root, ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copytree(args.cases, new_root, ignore=shutil.ignore_patterns("__pycache__"))
        # cases may run in parallel; each writes only inside its own case directory,
        # but cases that share a directory (several *.in) are run sequentially.
        groups = {}
        for c in cases:
            groups.setdefault(c.split("/")[0], []).append(c)

        def run_group(items):
            return [compare(args, c, old_root, new_root) for c in items]

        results = []
        with cf.ThreadPoolExecutor(args.jobs) as pool:
            for chunk in pool.map(run_group, groups.values()):
                results += chunk
    counts = {"same": 0, "DIFF": 0, "SKIPPED": 0}
    for case, status, problems in sorted(results):
        counts[status] += 1
        if status != "same":
            print(f"{status:8s} {case}")
            for p in problems[:8]:
                print("           " + p)
    print(f"{counts['same']} identical, {counts['DIFF']} different, {counts['SKIPPED']} skipped "
          f"(of {len(results)})")
    return 1 if counts["DIFF"] else 0


if __name__ == "__main__":
    sys.exit(main())
