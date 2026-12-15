"""Follow apparently simultaneous VST fifth detections in an independent instrument."""
from vst_extra import *
from north_fields import all_visits
import north_independent
from crowded_confirmation import filters
from sky import unit,lonlat

def packet2(key):
    w=base/f'field{key}'
    f=pd.read_csv(w/'years-orbits.csv')
    h=pd.read_csv(w/'years-misses.csv')
    z=pd.read_csv(w/'years-positions.csv')
    hits=h[(h.miss<.8)&(abs(h.delta)<1.25)]
    a=survey()
    parts=[]
    for b in hits.itertuples():
        m,sha=extract(a,b.tile)
        v=pd.concat([z[z.case==b.case],m[m.id==b.id].assign(case=b.case)],ignore_index=True)
        assert len(v)==5 and v.id.is_unique
        parts.append(v)
    if not parts:return f,pd.DataFrame()
    d=pd.concat(parts,ignore_index=True)
    d.to_csv(w/'close.csv',index=False)
    return f[f.case.isin(hits.case)],d

def plan(v,r,key):
    g=solve_five(v,r)
    w=base/f'field{key}'
    ex=all_visits()
    h=ex[(abs(ex.dec-v.dec.mean())<4.)&(abs(ex.ra-v.ra.mean())<4.5)&ex.mjd.between(55801,59349)].copy()
    h['mid']=h.mjd+h.exptime/172800.
    h=h[np.min(abs(h.mid.values[:,None]-v.mjd.values),axis=1)>.55].copy()
    if not len(h):return
    rd,c,_=g.predict(h.mid.values,'W84')
    h['ra0'],h['dec0']=rd.T
    h['sep']=AS*norm(vec(*rd.T)-vec(h.ra,h.dec))/3600
    h['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    h['margin']=h.depth95+h['filter'].map(filters)-v.V.median()
    h=h[(h.sep<1.)&(h.sigma<2.)&(h.margin>.2)&h['filter'].isin(['r','i','z','g'])].copy()
    h['score']=h.margin-2.*h.sigma-.7*h.fwhm-.3*h.sep
    h=h.sort_values('score',ascending=False)
    h.to_csv(w/f'visits-{r.case}.csv',index=False)
    print('survey',r.case,len(h),'nights',h.mid.astype(int).nunique(),flush=True)
    print(h[['mid','expnum','filter','sep','sigma','margin','exptime']].head(4).round(4).to_string(index=False),flush=True)
    return h

def stationary(key,v):
    w=base/f'field{key}'
    parts=[]
    for u in v.drop_duplicates('id').itertuples():
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        start=time.monotonic()
        try:
            x=analyze(u)
            if len(x):
                print(u.id,'central',x.sn.round(1).tolist(),'nearest',x.sep.round(2).tolist(),flush=True)
                parts.append(x)
        except Exception as e:
            print(type(e).__name__,str(e)[:100],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        if time.monotonic()-start>1:time.sleep(18)
    if parts:pd.concat(parts,ignore_index=True).to_csv(w/'close-deep.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('key',type=int)
    p.add_argument('--images',action='store_true')
    p.add_argument('--image',nargs=2,type=int)
    a=p.parse_args()
    f,d=packet2(a.key)
    if len(d):
        for j,r in f.iterrows():
            if a.image and r.case!=a.image[0]:continue
            q=plan(d[d.case==r.case].reset_index(drop=True),r,a.key)
            if a.image:
                north_independent.w=base/f'field{a.key}'
                north_independent.image(list(q.itertuples())[a.image[1]])
        if a.images:stationary(a.key,d)
