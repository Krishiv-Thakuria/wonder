"""Profile three nights using ordinary single detections and a rate, then predict other dates."""
from decam_hybrid import *
from survey_match import coordinates
from ztf_sparse import fitall
from ztf_extra import match,build as compile_prediction,keys
from pathlib import Path
import json

def build():
    src=Path('decam_hybrid.cpp').read_text().replace('#include "survey_seasons.cpp"',Path('survey_seasons.cpp').read_text())
    for a,b in [('1./49.','1./27.'),('1./54.','1./29.')]:
        assert a in src
        src=src.replace(a,b)
    lib=workspace/'hybrid.so'
    subprocess.run(['c++','-std=c++17','-shared','-fPIC','-O3','-I.','-x','c++','-','-o',lib],check=True,text=True,input=src)
    f=ct.CDLL(str(lib.resolve())).hybrid
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f

def encode(q):
    # Compress each measured two-component rate to two nearby directions.
    # Match the rate error at a nominal ~0.15 arcsec positional error.
    base=np.minimum(q.span.to_numpy(),.21/q.err.to_numpy())
    dt=(base[:,None]*np.array([-.5,.5])).ravel()
    v=q.iloc[np.repeat(np.arange(len(q)),2)].reset_index(drop=True)
    u=vec(v.ra,v.dec)
    w=np.einsum('nij,ni->nj',basis(u)[:,:2],v[['vx','vy']].to_numpy())
    a,b=lonlat(unit(u+w*dt[:,None]/AS))
    k=['id','ra','dec','mjd','V']
    return v.assign(ra=a,dec=b,mjd=v.mjd+dt/24)[k]

def search(w,key,region,f,x,ex,fn,predict):
    ra,dec,r=region
    center=(ra,dec)
    t=time.monotonic()
    z=pd.read_csv(f)
    u=prepare(z[z.ndet==1],ex,wide=True).dropna(subset=['V'])
    u=u.drop_duplicates('id').sort_values(['mjd','ra']).reset_index(drop=True)
    if not len(u):return
    q=x[AS*norm(vec(x.ra,x.dec)-vec(ra,dec))<3600*(r+1.16)].copy()
    # At least one nearby singleton visit is needed for a motion to seed a search.
    tree=cKDTree(u.mjd.to_numpy()[:,None])
    q=q[tree.query(q.mjd.to_numpy()[:,None])[0]<128.].reset_index(drop=True)
    if not len(q):return
    c=encode(q)
    d=pd.concat([c,u[c.columns]],ignore_index=True)
    p=coordinates(d,center)
    cnt=np.zeros(5,dtype='i8')
    file=w/'temp.csv'
    code=fn(p.ctypes.data,len(q),len(d),str(file).encode(),cnt.ctypes.data,128.)
    if code:raise RuntimeError(str(cnt))
    h=pd.read_csv(file)
    file.unlink()
    a=fitall(d,h,center,'W84',29.)
    row=dict(key=key,anchors=len(q),singles=len(u),counts=cnt.tolist(),fits=len(a))
    if len(a):
        j=a[keys].to_numpy()
        a['H']=np.median(d.V.to_numpy()[j],axis=1)-10*np.log10(a.r)
        a['span']=np.ptp(d.mjd.to_numpy()[j],axis=1)
        a['master']=q.id.to_numpy()[a.anchor]
        a['ids']=[' '.join(dict.fromkeys(v)) for v in d.id.to_numpy()[j]]
        a=a[a.H<6.22].sort_values('rms2').reset_index(drop=True)
    row['luminous']=len(a)
    if len(a):
        s,stats=match(predict,u,a,(ra,dec,r+.08),w,window=2700,station='W84',seeds=d)
        row['tests']=stats.tolist()
        used=set(' '.join(a.ids).split())
        if len(s):
            s=s[s.sep<3.25].copy()
            s['mjd']=u.mjd.to_numpy()[s.member]
            s['V']=u.V.to_numpy()[s.member]
            s['dV']=s.V.to_numpy()-q.V.to_numpy()[a.anchor.to_numpy()[s.trial]]
            row['hits']=s[s.sep<1.5].groupby('control').size().reindex(range(9),fill_value=0).tolist()
            used.update(s.id)
            s.to_csv(w/'hits.csv.gz',index=False)
        q[q.id.isin(used)].to_csv(w/'masters.csv.gz',index=False)
        u[u.id.isin(used)].to_csv(w/'objects.csv.gz',index=False)
        a.to_csv(w/'solutions.csv.gz',index=False)
    row['seconds']=round(time.monotonic()-t,3)
    print(row,flush=True)
    return row
def run():
    fn=build()
    pred=compile_prediction(workspace)
    ex=all_visits()
    x=pd.read_csv(workspace/'anchors.csv.gz')
    sets={k:(a,b,r,f) for k,a,b,r,f in patches()}
    for key in pd.read_csv(workspace/'layout.csv').key:
        if (ROOT/'halt').exists() or (workspace/'stop').exists():return
        w=workspace/key
        w.mkdir(exist_ok=True)
        if (w/'stats.json').exists():continue
        a,b,r,f=sets[key]
        row=search(w,key,(a,b,r),f,x,ex,fn,pred)
        (w/'stats.json').write_text(json.dumps(row))
if __name__=='__main__':run()
