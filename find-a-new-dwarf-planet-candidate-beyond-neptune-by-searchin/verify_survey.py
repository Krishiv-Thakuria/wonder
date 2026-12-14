"""Replay the compact survey results, using a clean output directory."""
from pathlib import Path
import subprocess,sys,tempfile,os
from sky import DATA

tests=[
 ('season_recap.py --frozen','87 paths 75 sets'),
 ('season_gonggong.py --frozen','nights 10'),
 ('season_motion.py --frozen','others 19'),
 ('season_more_motion.py --frozen','others 12'),
 ('survey_totals.py snapshot','total checked 491'),
 ('survey_farcase.py --frozen','97036_1962'),
 ('b1_full.py --frozen','nominal H'),
 ('b1_extended.py --frozen','nights 9'),
 ('b1_five.py --offline','nights 10 sources 55'),
 ('b1_motion.py','motion discrepancy 0.157'),
 ('dense_case.py --frozen','rms 0.3297'),
 ('season_case.py --astrometry-only','0002-2215-38197'),
 ('season_case.py --second --astrometry-only','0007-348-12861')]


def run():
    here=Path(__file__).resolve().parent
    data=DATA.resolve()
    data.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=data,prefix='compact-') as new:
        for name in ['de440s.bsp','ObsCodes.html','Distant.txt']:
            src=data/name
            if src.exists():(Path(new)/name).symlink_to(src)
        env=dict(os.environ,SKY_DATA=new)
        for cmd,evidence in [('survey_api.py','')]+tests:
            z=subprocess.run([sys.executable,*cmd.split()],cwd=here,env=env,text=True,capture_output=True)
            if z.returncode or evidence not in z.stdout:
                print(z.stdout[-1500:],z.stderr[-1500:])
                raise SystemExit('Check failed for '+cmd)
            print('passed',cmd,flush=True)


if __name__=='__main__':run()
