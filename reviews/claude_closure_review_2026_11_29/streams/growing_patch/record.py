"""Repeat a named bounded patch computation in a fresh project-relative directory."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[4]
FOLDER = Path(__file__).resolve().parent.relative_to(ROOT)

# The base evolution, closed-stock model and integer-ledger controls have distinct entry points.
PROGRAMS = {
    "control": ("evolve.py",),
    "growing": ("evolve.py",),
    "alternate": ("evolve.py",),
    "wide": ("evolve.py",),
    "resolution": ("evolve.py",),
    "contrast": ("evolve.py",),
    "contrast_wide": ("integer_current.py", "open"),
    "contrast_wide_alt": ("evolve.py",),
    "contrast_wide_resolution": ("evolve.py",),
    "contrast_wide_extent": ("integer_current.py", "extended"),
    "closed": ("refined.py", "closed"),
    "closed_alt": ("refined.py", "closed"),
    "closed_resolution": ("integer_current.py", "closed"),
    "closed_alt_resolution": ("integer_current.py", "closed"),
}


def child_command(name, bounds, python, result):
    script, *mode = PROGRAMS[name]
    return [python, "-B", str(FOLDER/script), *mode, bounds["foot"], str(bounds["amplitude"]),
            str(bounds["width"]), str(bounds["N"]), str(result)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=PROGRAMS)
    parser.add_argument("runner", help="Mathbox run_experiment.py")
    parser.add_argument("python", help="child Python interpreter")
    parser.add_argument("output", nargs="?", type=Path, help="fresh project-relative run directory")
    parser.add_argument("--dry-run", action="store_true", help="print the child argv, without running")
    options = parser.parse_args()
    contract = FOLDER/f"{options.name}_contract.json"
    data = json.loads((ROOT/contract).read_text())
    output = options.output or FOLDER/f"repeat_{options.name}"
    result = output/"result.json"
    child = child_command(options.name, data["mathematics"]["bounds"], options.python, result)
    if options.dry_run:
        print(json.dumps(child))
        return
    args = [sys.executable, options.runner, "--root", str(ROOT), "--output", str(output),
            "--contract", str(contract), "--result", str(result), "--timeout", "600", "--max-threads", "1"]
    for path in data["execution_artifacts"]:
        args += ["--input", path]
    subprocess.run(args + ["--"] + child, cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
