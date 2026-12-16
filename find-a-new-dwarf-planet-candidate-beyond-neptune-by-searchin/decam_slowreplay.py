"""Re-evaluate the three unusual slow trails and all other detections in their neighborhoods."""
from decam_slowbound import *
from pathlib import Path
import shutil,tempfile,argparse
from decam_fragmentslow import near
raw=Path('measurements')/'slow-neighbors'
cases={11:[2],9:[33,36]}
def freeze():
    ids=set()
    for i,keys in cases.items():
        p=store/str(i)
        w=raw/str(i)
        (w/'slow').mkdir(exist_ok=True,parents=True)
        for name in ['measure.csv.gz','slow/measure.csv.gz','slow/objects.csv.gz','rates.csv']:
            shutil.copyfile(p/name,w/name)
            if name.endswith('measure.csv.gz'):ids.update(pd.read_csv(p/name).exposure)
    ex=all_visits()
    ex[ex.exposure.isin(ids)].to_csv(raw/'visits.csv',index=False)
def replay(w):
    ex=pd.read_csv(raw/'visits.csv')
    shutil.copytree(raw,w)
    for i,keys in cases.items():
        p=w/str(i)
        near(p,keys,ex)
        for k in keys:
            d=pd.read_csv(p/'slow'/f'sources-{k}.csv')
            x=d[d.base]
            assert len(x)==4
            a=constrained(x)
            s=a.iloc[0]
            assert s.r>100
            e=elements(s[statecols].to_numpy(float))
            print(i,k,'chi rms max r H e',np.round([s.chi,s.rms,s['max'],s.r,s.H,e['e']],5),flush=True)
            extra=d[(abs(d.hours)<9)&~d.base]
            assert extra.gap.min()>.6
            for t in x.itertuples():
                h=d[(abs(d.hours-t.hours)>14)&~d.base].copy()
                h['sep']=np.hypot(h.dx-t.dx,h.dy-t.dy)
                if len(h):
                    z=h.nsmallest(1,'sep').iloc[0]
                    print(t.expnum,z.objectid,'hours',round(z.hours-t.hours,3),'arcsec',round(z.sep,4))
    print('passed')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    if parser.parse_args().freeze:freeze()
    with tempfile.TemporaryDirectory() as tmp:replay(Path(tmp)/'demo')
