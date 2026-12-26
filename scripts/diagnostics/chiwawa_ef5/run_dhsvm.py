# =====================================================================
# run_dhsvm.py  -  one simulated year of DHSVM for every network
#
# Runs the INPUT files of build_networks.py (ref, asis, outlet, cut,
# pyflwdir) from 1970-10-01 to 1971-10-01 with cases/chiwawa/run.py of
# wader, which also checks that each run finished, has no NaN and closes
# its mass balance. Two runs at a time; three to five minutes each.
#
# Run:  python run_dhsvm.py [--jobs N] [variant ...]
# =====================================================================
import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

from common import CASE, DHSVM, INPUTS, WADER

VARIANTS = ("ref", "asis", "outlet", "cut", "pyflwdir")


def run(name, input_file, end):
    """Run one case; returns the status and the last lines of the output."""
    done = subprocess.run(
        [sys.executable, str(WADER / "cases" / "chiwawa" / "run.py"), "--case", str(CASE),
         "--dhsvm", str(DHSVM), "--input", str(input_file), "--name", name, "--end", end],
        capture_output=True, text=True)
    lines = [line for line in done.stderr.splitlines() if line.strip()]
    return done.returncode, lines


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("variant", nargs="*", default=list(VARIANTS))
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    failed = []
    with ThreadPoolExecutor(args.jobs) as pool:
        jobs = {name: pool.submit(run, name, INPUTS / f"INPUT.{name}", "10/01/1971-00")
                for name in args.variant}
        for name, job in jobs.items():
            code, lines = job.result()
            print(f"[{name}] {lines[-1] if code == 0 else ' | '.join(lines[-4:])}", flush=True)
            if code:
                failed.append(name)
    if failed:
        raise SystemExit(f"failed: {', '.join(failed)}")


if __name__ == "__main__":
    main()
