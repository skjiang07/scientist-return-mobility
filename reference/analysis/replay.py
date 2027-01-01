"""Rebuild the published comparisons for regional matching and topic coverage.

Use a frozen local data directory and an empty working directory outside the
repository. Intermediate records are confidential. No downloads or uploads.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import os
import hashlib
import sys
import shutil
import subprocess
import zipfile
import time
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REFERENCE = ROOT / "current"
LOCK = "4787d653d6ecbaf399ed655bacbd3a2e0d2b0fec9b3b26cdbffb748de3a49134"
STAGES = ("profiles", "estimates", "partitions", "compare")
MARK = "local-replay-v1"


def run(data: Path, work: Path, stage: str, jobs: int = 1) -> None:
    os.umask(0o077)
    data, work = data.resolve(), work.resolve()
    if not __debug__:
        raise SystemExit("Do not use -O. Assertions are part of the numerical checks.")
    if work.is_relative_to(ROOT.parent) or work.is_relative_to(data):
        raise SystemExit("Choose a new confidential working directory outside the repository and data.")
    snapshots = data / "openalex_snapshot_2026-10-14/parquet"
    works = data / "feasibility_2026-12-22/openalex_works_projected"
    geography = works.parent / "geography"
    ror = data / "nhb_design_2026-12-22/ROR"
    topics = data / "nhb_fit_2026-12-23/01_topics_and_boundaries.zip"
    stages = STAGES if stage == "all" else (stage,)
    if "profiles" in stages:
        for p in (snapshots, works, geography, ror, topics):
            if not p.exists():
                raise SystemExit(f"Missing input {p}")
        if work.exists():
            raise SystemExit("Work directory must be new for profiles or all.")
        work.mkdir(parents=True)
        (work / MARK).touch()
    elif not (work / MARK).is_file():
        raise SystemExit("Run profiles first.")
    env = {k: v for k, v in os.environ.items() if not k.startswith("RETURN_") and k != "W"}
    paths = dict(T=work, S=work, R=work, P=data.parent, Y=work / "m12",
                 R29=REFERENCE / "benchmarks", F24=REFERENCE / "benchmarks",
                 RETURN_RAW=data, RETURN_SNAPSHOT=snapshots, RETURN_WORKS=works,
                 RETURN_GEOGRAPHY=geography, RETURN_ROR=ror,
                 RETURN_WORK=work / "private", RETURN_RESULTS=work / "repeat",
                 RETURN_PEOPLE=work / "private/people", RETURN_ADDRESSES=work / "private/addresses",
                 RETURN_FIGURES=work / "generated", MPLCONFIGDIR=work / "mpl",
                 NUMBA_CACHE_DIR=work / "numba")
    env.update({k: str(v) for k, v in paths.items()})
    env.update(PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", DUCKDB_THREADS="4", TZ="UTC")
    env["PYTHONPATH"] = os.pathsep.join([str(HERE/"topics"), str(HERE/"opportunities"),
                                          *filter(None, env.get("PYTHONPATH", "").split(os.pathsep))])
    for d in ("private/people", "private/ext", "private/addresses", "logs", "work", "generated",
              "repeat", "mpl", "table", "numba"):
        (work/d).mkdir(exist_ok=True, parents=True)
    def execute(program: Path, *args: str) -> None:
        label = "_".join([program.stem, *args])
        log = work / "logs" / f"{label}.log"
        print(f"{time.strftime('%H:%M:%S')} {label}", flush=True)
        with log.open("w") as handle:
            result = subprocess.run([sys.executable, "-Bu", str(program), *args],
                                    cwd=work, env=env, stdout=handle, stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(f"Stage failed. Inspect {log} in the confidential workspace.")
    def compute(program: str, *args: str) -> None:
        execute(HERE / "opportunities" / (program + ".py"), *args)
    for name in stages:
        if name != "profiles" and not (work / (STAGES[STAGES.index(name)-1] + ".ok")).exists():
            raise SystemExit(f"Missing preceding step for {name}.")
        if name == "profiles":
            with topics.open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != LOCK:
                    raise SystemExit("The aligned topics file does not match the study snapshot.")
            with zipfile.ZipFile(topics) as archive:
                for member in archive.namelist():
                    if member.startswith("cache/pins/"):
                        continue
                    if not (work / member).resolve().is_relative_to(work / "m12"):
                        raise ValueError("Unexpected file in the aligned topics archive")
                    archive.extract(member, work)
            # Whitelist the baseline files used to build the analytic cohorts.
            baseline = ROOT.parent
            manifest = baseline / "SHA256SUMS"
            for entry in manifest.read_text().splitlines():
                expected, rel = entry.split("  ", 1)
                if rel != "settings.py" and not (rel.startswith(("prepare/", "analysis/"))
                                                 and rel.endswith((".py", ".csv"))):
                    continue
                src = baseline / rel
                if src.is_symlink() or not src.resolve().is_relative_to(baseline):
                    raise ValueError("Invalid baseline source")
                if hashlib.sha256(src.read_bytes()).hexdigest() != expected:
                    raise ValueError(f"Unexpected file contents for {rel}")
                dest = work / "repo" / rel
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(src, dest)
            for i in range(1, 10):
                script, = (work/"repo/prepare").glob(f"{i:02d}_*.py")
                execute(script)
            for task, args in [("prep24", ()), ("scan24", ()), ("exact24", ()),
                               ("topics24", ("profiles", "main")), ("score24", ("main",))]:
                execute(HERE / "topics" / (task+".py"), *args)
        if name == "estimates":
            for script in ("matched28", "opportunities30", "crosslookup30", "pair_scale30",
                           "behaviour30", "routes30", "prep30"):
                compute(script)
            (work/"v28").mkdir(exist_ok=True)
            for name28 in ("same_pool", "same_pool_paired"):
                shutil.copyfile(REFERENCE / f"benchmarks/table/{name28}.csv", work/f"v28/{name28}.csv")
            compute("support29")
        if name == "partitions":
            specifications = []
            for pool in ("main", "second", "one-one"):
                for reps in (["1000", "1999"] if pool == "main" else ["1000"]):
                    for mode in (("original" if reps == "1000" else "another"), "geometry", "within"):
                        specifications.append((pool,mode,reps))
            def run_pair(spec):
                for script in ("partition30","stats30"):
                    compute(script, *spec)
            with ThreadPoolExecutor(max_workers=jobs) as pool:
                list(pool.map(run_pair, specifications))
            compute("contrasts30")
            compute("paired31")
            compute("recheck30")
        if name == "compare":
            import pandas as pd
            fixed = {"assessment_frame", "counts", "weighted_bounds", "main_comparisons", "earlier_links", "panel_b_audit", "panel_c_audit",
                     "panel_c_joint", "panel_c_contributions", "panel_c_limits"}
            n = 0
            for ref in sorted((REFERENCE/"aggregate").glob("*.csv")):
                if ref.stem in fixed:
                    continue
                candidate = work / "table" / ref.name
                pd.testing.assert_frame_equal(pd.read_csv(ref), pd.read_csv(candidate),
                                              check_exact=False, atol=1e-7, rtol=1e-7)
                n += 1
            print(f"Compared {n} aggregate tables from scratch.", flush=True)
        (work/(name+".ok")).touch()
        print("Complete", name, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--stage", choices=(*STAGES, "all"), default="all")
    parser.add_argument("--jobs", type=int,choices=range(1,5),default=1,help="Concurrent jobs for independent partition runs.")
    opt = parser.parse_args()
    run(opt.data, opt.work, opt.stage, opt.jobs)
