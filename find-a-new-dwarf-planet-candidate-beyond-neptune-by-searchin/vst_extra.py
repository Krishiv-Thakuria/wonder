"""Measure a possible fifth visit and check the five VST positions against DR10."""
from vst_recheck import *
from ztf_sparse import seasons
from known import intersections,Catalog

def packet():
    a=survey()
    w=base/'field6383'
    f=pd.read_csv(w/'years-orbits.csv')
    h=f[f.case==666].iloc[0]
    z=pd.read_csv(w/'years-positions.csv')
    m,sha=extract(a,9224)
    v=pd.concat([z[z.case==666],m[m.id=='V9224_13_30'].assign(case=666)],ignore_index=True)
    assert len(v)==5 and v.id.is_unique
    print('visits',v[['id','band','V','mjd','err','shape']].round(3).to_string(index=False),flush=True)
    v.to_csv(w/'fifth.csv',index=False)
    return v,h

def images(v):
    w=base/'field6383'
    parts=[]
    for u in v.itertuples():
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
    if parts:pd.concat(parts,ignore_index=True).to_csv(w/'fifth-deep.csv',index=False)

def solve_five(v,h):
    st=h[cols].values.astype(float)
    g=Fit(v.mjd,site,v.ra,v.dec,.22,epoch=h.epoch,limits=(53000.,62000.)).solve(st)
    print('orbit',elements(g.state),'rms',g.rms,'residuals',norm(g.res).round(3),flush=True)
    for i,r in v.iterrows():
        b=v.drop(index=i)
        q=Fit(b.mjd,site,b.ra,b.dec,.22,epoch=h.epoch,limits=(53000.,62000.)).solve(g.state)
        p,c,_=q.predict(np.array([r.mjd]),site)
        print('omit',r.id,'error',round(AS*norm(vec(*p[0])-vec(r.ra,r.dec)),3),'major',round(np.sqrt(np.linalg.eigvalsh(c[0])[1]),3),flush=True)
    return g

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--images',action='store_true')
    p.add_argument('--itf',action='store_true')
    a=p.parse_args()
    v,h=packet()
    g=solve_five(v,h)
    if a.images:images(v)
    if a.itf:
        b=intersections(g.state,g.epoch)
        print('ITF',len(b),b.head(5).to_string(index=False),flush=True)
