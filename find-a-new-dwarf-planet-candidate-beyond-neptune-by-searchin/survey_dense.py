"""Independent short arcs in the high-cadence field at (34.5,-4.9).

Run single-threaded and save a checkpoint per band group. Test fitted paths
against *all* selected bands including exposures unused by the quartet.
"""
import argparse, json, time
import pandas as pd, numpy as np
from scipy.spatial import cKDTree
from survey_api import ROOT
from survey_match import prepare, run, build
from survey_fields import exposures
from survey_download import trial, get, fields
from survey_fit import fit
from survey_bound import profile
from sky import observer, norm, vec, AS, elements
from fink_orbits import project

tile=4
dest=ROOT/'dense'
center=trial[4][:2]


def load():
    dest.mkdir(parents=True,exist_ok=True)
    name=dest/'all.csv.gz'
    if not name.exists():
        src=dest/f'{tile:04d}.csv.gz'
        if not src.exists():
            get(tile,dict(fields())[tile])
            src=ROOT/'fields'/f'{tile:04d}.csv.gz'
        exp=exposures().sort_values('mjd').reset_index(drop=True)
        batches=[prepare(x,exp,wide=True) for x in pd.read_csv(src,chunksize=120000)]
        q=pd.concat(batches).sort_values('mjd').reset_index(drop=True)
        q.to_csv(name,index=False,compression={'method':'gzip','compresslevel':1})
    return pd.read_csv(name)


def select(q,band):
    a=q[(q['flags']==0)&(q.bsemi>.6*q.asemi)&(q.fwhm/q.seeing).between(.65,1.45)&(q.err<.16)]
    return a[a['filter'].isin(list(band))]


def search(q,band):
    d=select(q,band)
    key=dest/band
    if not key.with_suffix('.json').exists():
        start=time.time()
        # Reuse the proven matcher without rebuilding a library in use elsewhere.
        import ctypes as ct,subprocess
        lib=dest/'quad.so'
        subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared','survey_quad.cpp','-o',str(lib)],check=True)
        f=ct.CDLL(str(lib.resolve())).quad
        f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
        f.restype=ct.c_int
        print('starting',band,len(d),'visits',d.mjd.nunique(),flush=True)
        used,n=run(f,d,center,key.with_suffix('.csv'))
        used.to_csv(dest/(band+'-sources.csv.gz'),index=False)
        key.with_suffix('.json').write_text(json.dumps(dict(bands=band,kept=len(d),counts=n.tolist())))
        print(band,n.tolist(),'seconds',round(time.time()-start,2),flush=True)
    d=pd.read_csv(dest/(band+'-sources.csv.gz'))
    seeds=pd.read_csv(key.with_suffix('.csv'))
    ids=seeds[['i','j','k','l']].values
    seeds['span']=np.ptp(d.mjd.values[ids],axis=1)
    seeds['H']=np.median(d.V.values[ids],axis=1)+10*np.log10(seeds.g.values)
    good=seeds[(seeds.rms<.42)&(seeds.span>8)&(seeds.H<6.8)]
    print(band,'preselected',len(good),'of',len(seeds),flush=True)
    return d,good


def check(q,d,good,band):
    # Nearest-neighbour test per exact exposure time on a single 4-D tree.
    exp,idx=np.unique(q.mjd.values,return_inverse=True)
    obs=observer(exp,'W84')
    coord=vec(q.ra,q.dec)*AS
    tree=cKDTree(np.column_stack([coord,idx*8.]))
    out=[]
    for i,s in good.iterrows():
        x=d.iloc[s[['i','j','k','l']].values.astype(int)]
        p=profile(x)
        if p is None or p['rms']>.28:continue
        use=np.flatnonzero(abs(exp-p['epoch'])<150)
        v=project(p['state'],p['epoch'],exp[use],obs[use])
        sep,j=tree.query(np.column_stack([v*AS,use*8.]),distance_upper_bound=1.6)
        hit=sep<1.6
        a=q.iloc[j[hit]].copy()
        a['sep']=sep[hit]
        a=a[(~a.id.isin(x.id))&(abs(a.V-x.V.median())<1.3)]
        a=a[np.min(abs(a.mjd.values[:,None]-x.mjd.values),axis=1)>.4]
        rec=dict(seed=i,r=p['r'],H=p['H'],lo=p['lo'],hi=p['hi'],span=s.span,rms=p['rms'],
                 ids=' '.join(x.id),extra=len(a),more=' '.join(a.id),
                 nights=a.mjd.astype(int).nunique(),closest=a.sep.min())
        out.append(rec)
        if len(a):
            print(band,i,round(p['r'],2),round(p['H'],2),'extra nights',rec['nights'],
                  'closest',round(rec['closest'],3),flush=True)
        if (ROOT/'halt').exists():break
    pd.DataFrame(out).to_csv(dest/(band+'-result.csv'),index=False)
    print('complete',band,len(out),'support',sum(z['extra']>0 for z in out),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--bands',nargs='+',default=['gri','z'])
    p.add_argument('--tile',choices=(4,28),type=int,default=4)
    args=p.parse_args()
    tile=args.tile
    if tile!=4:
        dest=ROOT/f'dense{tile}'
        center=dict(fields())[tile][:2]
    q=load()
    for b in args.bands:
        if (ROOT/'halt').exists():break
        if (dest/(b+'-result.csv')).exists():continue
        d,s=search(q,b)
        check(q,d,s,b)
