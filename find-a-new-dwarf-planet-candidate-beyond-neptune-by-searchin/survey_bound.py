"""Profile only elliptic solutions for the NSC paths and find additional sightings."""
import argparse,time
from anchors import Arc
from sky import dtype, AS, norm, vec, observer
from survey_api import ROOT
from survey_download import fields
from fink_orbits import project
import numpy as np
import pandas as pd


def profile(x):
    raw=np.zeros(len(x),dtype=dtype)
    for col in ['mjd','ra','dec','mag']:
        raw[col]=x[col].values
    raw['code']=b'W84'
    arc=Arc(raw)
    sol=arc.grid(nr=1400,nv=35)
    if sol is None:return None
    s,chi,rms,lo,hi=sol
    r=norm(s[:3])
    H=np.median(x.V.values-5*np.log10(r*norm(s[:3]-arc.o)))
    return dict(epoch=arc.epoch,state=s,r=r,chi=chi,rms=rms,lo=lo,hi=hi,H=H)


def scan(tile,mode):
    source=ROOT/mode
    out=ROOT/(mode+'-bound')
    out.mkdir(exist_ok=True)
    seeds=pd.read_csv(source/f'{tile:04d}.csv.gz')
    if not len(seeds):
        (out/f'{tile:04d}.csv').write_text('tile,seed\n')
        return
    d=pd.read_csv(source/f'{tile:04d}.sources.csv.bz2')
    t,ix=np.unique(d.mjd.values,return_inverse=True)
    o=observer(t,'W84')
    allv=vec(d.ra,d.dec)
    results=[]
    for i,q in seeds.iterrows():
        ids=q[['i','j','k','l']].to_numpy().astype(int)
        x=d.iloc[ids]
        f=profile(x)
        if f is None:continue
        st=f.pop('state')
        near=(abs(d.mjd.values-f['epoch'])<145)&(abs(d.V.values-x.V.median())<1.3)
        near[ids]=False
        use=np.flatnonzero(near)
        pred=project(st,f['epoch'],t,o)
        offsets=norm(allv[use]-pred[ix[use]])*AS
        matches=use[offsets<1.5]
        rec=dict(tile=tile,seed=i,**f,extra=len(matches),extras=','.join(str(z) for z in matches),
                 **dict(zip(['x','y','z','vx','vy','vz'],st)))
        results.append(rec)
        print(mode,tile,i,'R',round(f['r'],2),'range',round(f['lo'],2),round(f['hi'],2),
              'H',round(f['H'],2),'RMS',round(f['rms'],3),'extra',len(matches),flush=True)
    pd.DataFrame(results).to_csv(out/f'{tile:04d}.csv',index=False)


def run(minutes,modes=('pairs','paired')):
    end=time.time()+60*minutes
    failed=set()
    while True:
        for tile,_ in fields():
            for mode in modes:
                if (mode,tile) in failed:continue
                if not (ROOT/mode/f'{tile:04d}.json').exists():continue
                if (ROOT/(mode+'-bound')/f'{tile:04d}.csv').exists():continue
                try:scan(tile,mode)
                except Exception as e:
                    print('failed',tile,mode,repr(e)[:150],flush=True)
                    failed.add((mode,tile))
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(40)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    p.add_argument('--sub',nargs='+',default=['pairs','paired'])
    a=p.parse_args()
    run(a.minutes,a.sub)
