"""Follow a two-night slow motion close to the Galactic center."""
from decam_speed import *
from season_identify import lookup
from types import SimpleNamespace
from sky import rows
from astropy.time import Time
from orbit import Fit
from arc_nodes import limited
import requests
target=folder/'bulge'
def field(i,ex):
    k,p,r=next(z for z in pointings() if z[0]==f'galactic-{i:03d}')
    return collect([(k,p,r)],ex)
def group(ids=(16,146)):
    a,b=load()
    return b.loc[' '.join(a.loc[list(ids)].ids).split()].sort_values('mjd').reset_index(drop=True)
def search(ids=(16,146),tile=8):
    target.mkdir(exist_ok=True)
    d=group(ids)
    ex=all_visits()
    w=field(tile,ex)
    x=arc(d)
    b=w[w.mjd.astype(int).isin(d.mjd.astype(int))].copy()
    def project(st):
        t,j=np.unique(b.mjd.values,return_inverse=True)
        pos=predict(st[None,:],tdb(t)-x.epoch,observer(t,'W84'))[0][0]
        return AS*norm(vec(b.ra,b.dec)-pos[j])
    st=x.grid(1000,21)[0]
    b['sep']=project(st)
    v=b[b.sep<1.6].sort_values('mjd').copy()
    print('all night',len(b),'targets',len(v),'times',v.expnum.nunique(),flush=True)
    print(v.groupby(v.mjd.astype(int)).agg(n=('sep','size'),bright=('V','min'),faint=('V','max'),med=('V','median'),p90=('sep',lambda x:x.quantile(.9))),flush=True)
    v.to_csv(target/'near.csv',index=False)
    y=v[v.sep<.42].sort_values('sep').drop_duplicates('expnum').sort_values('mjd').reset_index(drop=True)
    y.to_csv(target/'points.csv',index=False)
    print('matched',len(y),'nights',y.mjd.astype(int).value_counts().to_dict(),Time(y.mjd.iat[0],format='mjd').iso,flush=True)
    z=arc(y)
    s,l,rms,lo,hi=z.grid(1700,31)
    print('rms,range',rms,lo,hi,elements(s),flush=True)
    r=rows()
    for offset in range(0,len(r),500000):
        q=r[offset:offset+500000]
        p=q[(abs(q['mjd']-x.epoch)<1.)&(abs(q['ra']-d.ra.mean())<.07)&(abs(q['dec']-d.dec.mean())<.04)]
        if len(p):print('ITF',len(p),np.unique(p['name'])[:12],flush=True)
def priors():
    target.mkdir(exist_ok=True)
    a,d=load()
    for k in [16,146,180,215,208,198,230,214,181]:
        if (ROOT/'halt').exists() or (folder/'halt').exists():return
        x=a.loc[k]
        r=SimpleNamespace(id=f'trail-{k}',ra=x.ra%360,dec=x.dec,mjd=x.mjd)
        try:
            cached=(target/(r.id+'.txt')).exists()
            t=lookup(r,target,'W84')
            print(k,[s[:175] for s in t.splitlines() if s.count('|')>9 and not s.startswith('#')][:4] or t[:30],flush=True)
            if not cached:time.sleep(53)
        except requests.RequestException as e:
            print(str(e)[:110],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(90)
if __name__=='__main__':search()
