"""Run compact checks with empty working storage using only the saved measurements."""
from pathlib import Path
from sky import DATA
import tempfile,subprocess,sys,os

tests=[
    ('verify_quartets.py','step 49'),
    ('bridge_inject.py','11236'),
    ('bridge_control.py','refined 26'),
    ('field56_check.py --frozen','exact 2015 DV249'),
    ('bridge_images.py --frozen --frames 0','056-98525-68233'),
    ('bridge_horizons.py','saved JPL offset 0.021'),
    ('crowded_known.py --frozen','nights 6'),
    ('crowded_report.py','predictions 43275'),
    ('crowded_six.py','trials 32'),
    ('galactic_report.py','999810'),
    ('galactic_case.py --frozen','2.3510'),
    ('galactic_null.py --frozen','passing fits 19'),
    ('red_blocks.py','predictions 95983'),
    ('crowded_six.py --band z','trials 71'),
    ('crowded_neighbors.py','anchors 71'),
    ('crowded_offsets.py','band z trials 568'),
    ('red_follow.py','combined 7 flagged 3'),
    ('red_extension.py','new trials 14 added sets 1')
]


def run():
    data=DATA.resolve()
    data.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=data,prefix='extension-') as tmp:
        for name in ['de440s.bsp','ObsCodes.html','Distant.txt']:
            if (data/name).exists():(Path(tmp)/name).symlink_to(data/name)
        env=dict(os.environ,SKY_DATA=tmp)
        for cmd,evidence in [('survey_api.py','')]+tests:
            p=subprocess.run([sys.executable,*cmd.split()],env=env,cwd=Path(__file__).resolve().parent,
                             capture_output=True,text=True)
            if p.returncode or evidence not in p.stdout:
                print(p.stdout[-1500:],p.stderr[-1500:])
                raise SystemExit('Failed '+cmd)
            print('passed',cmd,flush=True)


if __name__=='__main__':run()
