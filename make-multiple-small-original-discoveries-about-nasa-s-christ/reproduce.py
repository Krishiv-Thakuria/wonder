"""Run published pipelines in order. No shell, no credentials, no parallel downloads."""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import time

# Individual sections can use committed tables from earlier sections.
# Image manifests and the two frozen prediction tables must be retained.
GROUPS={
    "blinkers": "blink checks figures ground",
    "resolved": "resolved train cycles pairfigure",
    "seasons": "seasons compare optplot shuffle",
    "images": "remeasure",
    "infrared": "colors ircatalogs w2phot irfigure counterpart",
    "forecast": "withheld wavecheck older extrapolation",
    "field": "irfield localgaia crossrefs comparison alertimages",
    "ground": "camera groundplot",
    "rhythms": "rhythms cadence rhythmplot",
    "pairs": "doublet doubleplot",
    "neighbor": "nearby",
    "phase": "phasecheck phaseaudit relative",
    "flagged": "straylight",
}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only",choices=GROUPS,nargs="+",help="Run just these groups, in published order")
    parser.add_argument("--offline",action="store_true",help="Fail on any cache miss")
    args=parser.parse_args()
    if not Path("results/forecast.csv").is_file():
        parser.error("Run from the project directory with its published results in place")
    env=os.environ.copy()
    env.setdefault("MPLBACKEND","Agg")
    env["OPENBLAS_NUM_THREADS"]=env["VECLIB_MAXIMUM_THREADS"]="1"
    if args.offline:
        env["NGC_OFFLINE"]="1"
    started=time.monotonic()
    failed=[]
    for name,names in GROUPS.items():
        if args.only and name not in args.only:
            continue
        for script in names.split():
            print(f"=== {name} / {script}.py ===",flush=True)
            cmd=[sys.executable,"-u",script+".py"]
            result=subprocess.run(cmd,env=env)
            if result.returncode:
                failed.append(script)
                print(f"FAILED {script}.py, continuing with independent scripts",file=sys.stderr,flush=True)
    print("Elapsed seconds",round(time.monotonic()-started))
    if failed:
        raise SystemExit("Failed or incomplete scripts: "+", ".join(failed))
    print("Finished all selected scripts. Compare results to the pinned snapshot with git status.")


if __name__=="__main__":
    main()
