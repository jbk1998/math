"""Replay recorded checks without changing the checkout. Python 3.11+."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def replay(folder, name, *, fine_grid=False):
    directory = ROOT / folder
    script = directory / (name + ".py")
    label = "enclose_grid2" if fine_grid else name
    with tempfile.TemporaryDirectory() as temp:
        if fine_grid:
            source = script.read_text(encoding="utf-8")
            for old, new in [("U = 1 << 200", "U = 1 << 224"),
                             ("128, 64, 9, 7", "256, 52, 9, 7")]:
                if source.count(old) != 1:
                    raise ValueError("Check the current enclosure configuration")
                source = source.replace(old, new)
            script = Path(temp) / "fine_grid.py"
            script.write_text(source, encoding="utf-8")
        proc = subprocess.run([sys.executable, "-B", str(script)], cwd=directory,
                              stdout=subprocess.PIPE, check=True)
    expected = (directory / (label + ".log")).read_bytes()
    if proc.stdout.replace(b"\r\n", b"\n") != expected.replace(b"\r\n", b"\n"):
        raise SystemExit(f"Output differs from {folder}/{label}.log. Inspect before updating.")
    print("Matched", label, flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true",
                        help="Also run the second enclosure and graph checks (NumPy, SciPy)")
    options = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    for name in ("certify_numerics", "strength_checks", "extensions", "finite_audit",
                 "gap_example", "local_examples", "critical", "enclose"):
        replay("paper/checks", name)
    for name in ("tree_budget", "revision", "interval", "window_exact",
                 "first_price_general", "predictability", "geometry_test"):
        replay("checks", name)
    replay("experiments/finite", "count6")
    if options.extended:
        replay("paper/checks", "enclose", fine_grid=True)
        replay("checks", "compression")
    print("All selected outputs matched. This checks computations, not theorem validity.")


if __name__ == "__main__":
    main()
