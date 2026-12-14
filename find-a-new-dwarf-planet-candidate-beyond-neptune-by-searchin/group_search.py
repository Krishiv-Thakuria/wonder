"""Connect the six DEEP nights with centroids of short groups and singletons."""
import argparse,ctypes as ct,json,time,subprocess
from pathlib import Path
from survey_groups import folder,tiles
from survey_api import ROOT
from survey_match import coordinates
from survey_bound import profile
from survey_fit import fit,Catalog
from survey_expected import exact
from sky import norm,AS,vec,tdb,observer
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from fink_orbits import project


def build():
    lib=folder/'groups.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','survey_quad.cpp','-o',str(lib)],check=True)
    f=ct.CDLL(str(lib.resolve())).quad
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f


def sample(i):
    r=pd.read_csv(folder/f'{i}.csv.gz')
    r['mjd']+=60/86400.
    r['mag']=r.vrmag
    r['V']=r.vrmag+.10
    d=r[(r.deltamjd<.075)&(r.fwhm.between(.46,2.60))&
        (r.asemi*.50<r.bsemi)&(r.V<24.28)&(r.raerr<.45)&(r.decerr<.45)].copy()
    return r,d


def search(i,fn):
    raw,d=sample(i)
    # Round only for generating the templates. At 5 arcsec per hour,
    # 60 seconds of timing error corresponds to 0.083 arcsec.
    b=d.copy()
    b['mjd']=np.round(b.mjd*720)/720.
    p=coordinates(b,tiles[i][:2])
    idx=np.lexsort((p[:,1],p[:,0]))
    d=d.iloc[idx].reset_index(drop=True)
    q=np.ascontiguousarray(p[idx])
    c=np.zeros(5,dtype='i8')
    path=folder/f'{i}-seeds.csv'
    code=fn(q.ctypes.data,len(q),str(path).encode(),c.ctypes.data,35.)
    if code:raise ValueError(code)
    info=dict(raw=len(raw),tile=i,kept=len(d),merged=int(sum(d.ndet>1)),counts=c.tolist())
    print(info,flush=True)
    d.to_csv(folder/f'{i}-source.csv.gz',index=False)
    (folder/f'{i}-seeds.json').write_text(json.dumps(info))


def process(i,cat):
    d=pd.read_csv(folder/f'{i}-source.csv.gz')
    seeds=pd.read_csv(folder/f'{i}-seeds.csv')
    raw,_=sample(i)
    uv=vec(raw.ra,raw.dec)
    times,inv=np.unique(raw.mjd.values,return_inverse=True)
    pos=observer(times,'W84')
    base=folder/f'{i}-paths.csv'
    records=[]
    seen=set()
    for j,row in seeds.iterrows():
        ids=row[['i','j','k','l']].values.astype(int)
        q=d.iloc[ids].copy()
        if row.rms>.52:continue
        # Refit at mean UTC times in the source table.
        p=profile(q)
        if p is None or p['rms']>.24:continue
        pred=project(p['state'],p['epoch'],times,pos)
        sep=norm(pred[inv]-uv)*AS
        use=(sep<1.1)&(abs(raw.V-q.V.median())<1.35)
        x=raw[use].sort_values('mjd')
        label=' '.join(sorted(x.id))
        if label in seen or len(x)<5:continue
        seen.add(label)
        w=profile(x)
        if w is None or w['rms']>.32:continue
        k=len(x)//2
        where=cat.approx(float(tdb(x.mjd.iloc[k])),observer(np.array([x.mjd.iloc[k]]),'W84')[0])
        delta=AS*norm(where-vec(x.ra.iloc[k],x.dec.iloc[k]))
        a=delta.argmin()
        xy,_=exact(cat,a,x.mjd.values)
        known=AS*norm(vec(*xy.T)-vec(x.ra,x.dec))
        rec=dict(tile=i,seed=j,R=w['r'],H=w['H'],rms=w['rms'],lo=w['lo'],hi=w['hi'],
                 nights=x.mjd.astype(int).nunique(),groups=len(x),merged=sum(x.ndet>1),
                 measurements=x.ndet.sum(),near=cat.name[a],known_max=max(known),ids=label)
        records.append(rec)
        if len(records)<=15:
            print('group path',i,j,'r',round(w['r'],2),'H',round(w['H'],2),'rms',round(w['rms'],3),
                  'nights',rec['nights'],'count',len(x),'closest',cat.name[a],round(max(known),2),flush=True)
    pd.DataFrame(records).to_csv(base,index=False)
    print('complete',i,len(records),flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    args=cli.parse_args()
    end=time.time()+60*args.minutes
    folder.mkdir(exist_ok=True,parents=True)
    cat=Catalog()
    fn=build()
    while True:
        for i in range(len(tiles)):
            if (ROOT/'halt').exists():break
            if not (folder/f'{i}.csv.gz').exists():continue
            if not (folder/f'{i}-seeds.json').exists():search(i,fn)
            if not (folder/f'{i}-paths.csv').exists():process(i,cat)
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(65)
