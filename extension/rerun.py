"""Run the P0.2 analysis in a fresh local directory. No network transfers or paper changes."""
from pathlib import Path
import os,sys,subprocess,shutil,time,hashlib,zipfile,argparse,concurrent.futures
os.umask(0o077)
if not __debug__:raise RuntimeError("Assertions required.")
SRC=Path(__file__).resolve().parent
def announce(*args):print(" ".join([time.strftime("%Y-%m-%d %H:%M:%S UTC",time.gmtime()),*map(str,args)]),flush=True)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--work",type=Path,required=True,help="A new directory, outside data and code")
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--data",type=Path,help="The local data directory used by the pinned baseline replay")
    group.add_argument("--reuse-replay",type=Path,help="An existing private baseline with both profiles.ok and estimates.ok")
    parser.add_argument("--source",type=Path,help="Path to the pinned repository (defaults to the adjacent reference directory)")
    parser.add_argument("--jobs",type=int,choices=range(1,7),default=1)
    parser.add_argument("--skip-figures",action="store_true",help=argparse.SUPPRESS)
    parser.add_argument("--skip-report",action="store_true",help=argparse.SUPPRESS)
    args=parser.parse_args()
    work=args.work.expanduser().resolve()
    assert not work.exists() and not work.is_relative_to(SRC.parent)
    if args.data:assert not work.is_relative_to(args.data.expanduser().resolve())
    work.mkdir(parents=True,mode=0o700)
    (work/"local-P02-workspace").touch()
    for d in ["logs","mpl","numba","check","tables","private","figures"]: (work/d).mkdir()
    # Stage only the checked scripts and design notes, never local work products.
    for d,pattern in (("scripts","*.py"),("docs","*.md")):
        (work/d).mkdir()
        for src in sorted((SRC/d).glob(pattern)):
            if src.is_symlink():
                raise ValueError("Symlinks are not valid replay inputs")
            shutil.copyfile(src,work/d/src.name)
    plan=hashlib.sha256((work/"docs/plan.md").read_bytes()).hexdigest()
    assert plan=="feed6a17e51b1cc7698f271359248834c3113a29cbbf015d402a58d6a43de2e1"
    # The reference workflow is part of this repository.
    repo=args.source.expanduser().resolve() if args.source else SRC.parent/"reference"
    assert (repo/"analysis/replay.py").is_file()
    replay=args.reuse_replay.expanduser().resolve() if args.reuse_replay else work/"rebuild"
    env=os.environ.copy()
    for tag in ["RETURN_DRAWS","RETURN_SWEEPS","RETURN_BURN","PYTHONOPTIMIZE"]:env.pop(tag,None)
    for tag in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"]:env[tag]="1"
    env.update(P02_ROOT=str(work),P02_REPLAY=str(replay),P02_REPO=str(repo),
         PYTHONDONTWRITEBYTECODE="1",TZ="UTC",MPLCONFIGDIR=str(work/"mpl"),NUMBA_CACHE_DIR=str(work/"numba"))
    def cmd(label,arguments):
        announce("begin",label)
        with (work/"logs"/(label+".log")).open("w") as log:
            p=subprocess.run([sys.executable,"-Bu",*arguments],cwd=work,env=env,stdout=log,stderr=subprocess.STDOUT)
        if p.returncode:
            raise RuntimeError(f"{label} failed. Inspect {work/'logs'/(label+'.log')}.")
        announce("end",label)
    if args.data:
        data=args.data.expanduser().resolve()
        for phase in ["profiles","estimates"]:
            cmd("replay_"+phase,[str(repo/"analysis/replay.py"),"--data",str(data),"--work",str(replay),"--stage",phase])
    for f in ["estimates.ok","profiles.ok","private/people/movers.pq","private/ext/port_main.pq",
        "private/exposure_main.pq","table/return_associations.csv"]:assert (replay/f).is_file(),f
    def series(seq):
        for item in seq.split("|"):
            tokens=item.strip().split()
            cmd("_".join(tokens),[str(work/"scripts"/(tokens[0]+"33.py")),*tokens[1:]])
    series("base|donor|exposure|exposure check")
    def stagechoice():
        series("choice_data|space|choice_data wide|space wide")
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as executor:
        handles=[]
        def queue(sequence):handles.append(executor.submit(series,sequence))
        queue("random")
        choice=executor.submit(stagechoice)
        queue("alternative|pred_extra broader")
        queue("pred_extra departure")
        queue("predict primary|predict secondary|predict time")
        queue("pred_extra boost")
        queue("paths|diversity|divgroups|split paths")
        choice.result()
        queue("choice Du standard time no_contact same_org subfield_control")
        queue("choice Au standard time no_contact same_org subfield_control")
        queue("split pre main time subfield")
        queue("split wide main time")
        queue("split extended main time")
        queue("contacts|address|bridge")
        queue("choice describe|pairs|peer_rank")
        for f in handles:f.result()
    series("split collect|choice collect|nesthet|overview|verify")
    # The final article graphics use the aggregate command in the root run.py.
    (work/"P02_complete").touch()
    announce("Verified P0.2 processing. The work folder includes private person-level intermediate data.")
if __name__=="__main__":main()
