#!/usr/bin/env python3
"""CLI smoke test for the unused-setting warning.

usage: check_unused_key_warning.py <multiphysics-exe> <repo-root>

Runs a tiny solid-heat case twice from a temporary directory:
  * with a misspelled key  -> stderr must name it and suggest the right one
  * with the clean case    -> stderr must contain no 'never read' warning
and checks that both runs finish.
"""
import pathlib
import subprocess
import sys
import tempfile

exe, root = sys.argv[1], pathlib.Path(sys.argv[2])
source = root / "cases" / "solid_heat_verify" / "bdf2_coarse.in"
mesh = root / "cases" / "solid_heat_verify" / "mesh" / "slab.msh"

text = source.read_text(encoding="utf-8")
lines = []
for line in text.splitlines():
    if line.startswith("mesh ="):
        line = f"mesh = {mesh.as_posix()}"
    elif line.startswith("end_time"):
        line = "end_time = 0.2"
    elif line.startswith("output_interval"):
        continue  # a key the solid-heat solver never reads (found by this very warning)
    lines.append(line)
clean = "\n".join(lines) + "\n"
typo = clean.replace("temperature_relaxation", "temperature_relaxaton")
assert typo != clean


def run(case_text, name):
    with tempfile.TemporaryDirectory() as tmp:
        case = pathlib.Path(tmp) / name
        case.mkdir()
        (case / "case.in").write_text(case_text, encoding="utf-8")
        (case / "results").mkdir()
        done = subprocess.run([exe, str(case)], capture_output=True, text=True, timeout=300)
        return done


bad = run(typo, "typo")
good = run(clean, "clean")
failures = []
if bad.returncode != 0 or good.returncode != 0:
    failures.append(f"solver failed: {bad.stderr[-400:]} {good.stderr[-400:]}")
if "temperature_relaxaton" not in bad.stderr:
    failures.append("typo'd key is not reported on stderr:\n" + bad.stderr)
if "did you mean 'temperature_relaxation'" not in bad.stderr:
    failures.append("no 'did you mean' suggestion on stderr:\n" + bad.stderr)
if "never read" in good.stderr:
    failures.append("clean case produced an unused-key warning:\n" + good.stderr)
if failures:
    print("\n".join(failures))
    sys.exit(1)
print("ok: typo reported with suggestion; clean case silent")
