"""Test unused DECam predictions against image cutouts and other nights at the same sky position."""
from reflex_plan import *
from legacy import request as cutout,frames,score
from sky import DATA
import tarfile
def order(k):
    w=dest/f'{k:02d}'
    a=pd.read_csv(w/'screen.csv')
    d=pd.read_csv(w/'plan.csv')
    a=a[(a.seasons>=3)&(a.dV<1.06)&(a.H<5.35)&(a.q>20)]
    d=d[(d.trial.isin(a.trial))&(d.gap>3.)&(d.margin>.48)&(d.sep<.98)&
              (d.sigma<.54)&d['filter'].isin(['g','r','i','z'])].copy()
    for r in a.sort_values('rms').itertuples():
        b=d[d.trial==r.trial]
        for j,y in enumerate(b.groupby(b.mid.astype(int),sort=False).head(1).head(2).itertuples()):
            yield j,y
def tag(k,r):
    return f'reflex-{k:02d}-{int(r.trial)}-{int(r.expnum)}'
def measure(k,r):
    key=tag(k,r)
    src=cutout(key,r.ra0,r.dec0,size=94)
    records=[]
    for fr in frames(src):
        p=score(fr,[r.ra0,r.dec0])
        if not p:continue
        target=(int(r.expnum)==p['exp'])
        unit=10**(.4*(p['cal']-(r.depth95+bands[r.filter]-r.margin-bands[p['band']])))
        records.append(dict(tile=k,trial=int(r.trial),frame=r.expnum,target=target,
                 assumed_flux=unit,expected=unit/p['err'],**p))
    return pd.DataFrame(records)
def run(minutes,start=0,skip_near=False):
    plan=tables()[0] if skip_near else None
    end=time.monotonic()+60*minutes
    errors=0
    while True:
        queue=[]
        for f in sorted(dest.glob('??/screen.csv')):
            k=int(f.parent.name)
            if k<start:continue
            if skip_near and (out/f"{int(plan.loc[k].i)}-nearby.csv").exists():continue
            for j,r in order(k):
                z=f.parent/(tag(k,r)+'.csv')
                if not z.exists():queue.append((j,k,r,z))
        for j,k,r,z in sorted(queue,key=lambda v:v[:2]):
            if (ROOT/'halt').exists() or (dest/'stop').exists() or time.monotonic()>end:return
            if sum(p.stat().st_size for p in (DATA/'legacy').glob('reflex-*.tgz'))>160e6:return
            if (dest/'pause-images').exists():return
            print('checking',tag(k,r),r.margin,r.sigma,flush=True)
            try:
                cached=(DATA/'legacy'/(tag(k,r)+'.tgz')).exists()
                rows=measure(k,r)
                rows.to_csv(z,index=False)
                if len(rows):
                    targets=rows[rows.target]
                    print('result',k,r.trial,len(rows),'scheduled',len(targets),'score',targets.sn.round(3).tolist(),
                          'expected',targets.expected.round(2).tolist(),'background',round(rows[~rows.target].sn.median(),3),flush=True)
                else:print('no frames',flush=True)
                errors=0
                if not cached:time.sleep(52)
            except (ValueError,requests.RequestException,KeyError,tarfile.TarError,OSError) as exc:
                print('issue',type(exc).__name__,str(exc)[:110],flush=True)
                errors+=1
                if errors>=3 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(95)
        if time.monotonic()>end:return
        time.sleep(60)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=100)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--skip-near',action='store_true')
    a=p.parse_args()
    run(a.minutes,a.start,a.skip_near)
