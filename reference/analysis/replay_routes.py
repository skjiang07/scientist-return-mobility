"""Verify the primary route, timing and concentration results against the same snapshot.

Run after profiles. Geographic scripts operate on a separate set of derived data
and cannot replace the topic matching files. No employment records are used.
"""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REF = ROOT / "current/charts"


def verify(results: Path, expected: Path, names: str) -> None:
    for n in names.split():
        actual = pd.read_csv(results / f"{n}.csv")
        reference = pd.read_csv(expected / f"{n}.csv")
        pd.testing.assert_frame_equal(actual, reference, rtol=1e-7, atol=1e-7, check_exact=False)
        print("Checked", n, len(actual), flush=True)


def run(work: Path) -> None:
    if not __debug__:
        raise SystemExit("Do not turn off numerical checks.")
    os.umask(0o077)
    work = work.resolve()
    if work.is_relative_to(ROOT.parent) or not (work / "profiles.ok").is_file():
        raise SystemExit("Choose the confidential output from replay.py --stage profiles.")
    loc = work / "regional"
    private = loc / "private"
    (loc / "table").mkdir(parents=True, exist_ok=True)
    private.mkdir(exist_ok=True)
    for path in ("repo", "private/compact", "private/people", "private/codes.json"):
        target, link = work / path, loc / path
        assert target.exists(), path
        if link.is_symlink():
            assert link.resolve() == target
        else:
            link.symlink_to(target, target_is_directory=target.is_dir())
    env = {k: v for k,v in os.environ.items() if not k.startswith("RETURN_")}
    env.update(P=str(loc), R26=str(loc), G=str(REF), T=str(loc), S=str(loc),
               RETURN_WORK=str(private), RETURN_PEOPLE=str(private/"people"),
               RETURN_RESULTS=str(loc/"repeat"), NUMBA_CACHE_DIR=str(work/"numba"),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1")
    (loc / "repeat").mkdir(exist_ok=True)
    env["PYTHONPATH"] = os.pathsep.join([str(HERE/"topics"), str(HERE/"geography"),
        *filter(None, env.get("PYTHONPATH", "").split(os.pathsep))])
    def compute(path):
        print("Running",path.stem,flush=True)
        log = work / "logs" / (path.stem+".log")
        with log.open("w") as f:
            rc = subprocess.run([sys.executable,"-Bu",str(path)],env=env,cwd=loc,
                                stdout=f,stderr=subprocess.STDOUT).returncode
        if rc:
            raise SystemExit(f"See {log} in the private working directory.")
    for task in ["base25","flows25","spread25","signs26"]:
        compute(HERE/"geography"/(task+".py"))
    verify(loc/"table", REF/"source/table", "directions concentration concentration_groups")
    verify(loc/"table", REF/"table", "departure_exact")
    for task in ["routes_and_excess", "main_comparisons", "time_since_departure"]:
        compute(work/"repo/analysis"/(task+".py"))
    verify(loc/"repeat", ROOT.parent/"results",
           "routes_and_excess main_comparisons yearly_rates time_since_departure")
    (loc/"results.ok").touch()
    print("Core route and concentration estimates verified.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    run(parser.parse_args().work)
