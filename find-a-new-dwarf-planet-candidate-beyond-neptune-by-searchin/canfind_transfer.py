"""Build an uncertainty region for any astrometrically selected multi-night track."""
from canfind_nights import data
from canfind_span import *
import json
def track(w,ex,j=0):
    x,y=data(w,ex)
    r=pd.read_csv(w/'solutions.csv').iloc[j]
    pred=predict(r[statecols].to_numpy(float)[None],tdb(y.mjd.to_numpy())-r.epoch,observer(y.mjd.to_numpy(),'W84'))[0][0]
    offset=AS*norm(pred-vec(y.ra,y.dec))
    h=y[y.expnum.isin(json.loads(r.extra))&(offset<r['max']+.001)]
    z=pd.concat([x,h]).sort_values('mjd').reset_index(drop=True)
    assert len(z)==r.n and z.expnum.is_unique
    u=profile(z)
    s=u[u.delta<9]
    assert s.iloc[0].chi<r.chi+2
    print(z[['measid','ra','dec','mjd','sig','V']].round(6).to_string(index=False))
    print('family',len(s),s.iloc[0][['r','H','chi','rms']].round(4).to_dict(),flush=True)
    return z,s
def generate(k):
    ex=all_visits()
    w=folder/f'window-{k}'
    z,s=track(w,ex)
    s.to_csv(w/'family.csv',index=False)
    z.to_csv(w/'motion.csv',index=False)
    dates(s,ex).to_csv(w/'visits.csv',index=False)
    prior(s).to_csv(w/'itf.csv',index=False)
if __name__=='__main__':generate(99232)

def probe(k,regions,w=None):
    from canfind_other import query
    if w is None:w=folder/f'window-{k}'
    d=pd.read_csv(w/'visits.csv')
    s=pd.read_csv(w/'family.csv')
    for i,j in regions:
        p=w/f'other-{i}.csv.gz'
        if p.exists():continue
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        v=d[d.night.between(i,j-1)].copy()
        xyz=vec(v.ra,v.dec)
        m=unit(xyz.mean(axis=0))
        a,b=lonlat(m)
        radius=max(AS*norm(xyz-m))/3600.+1.116
        q=query(s,d,i,j)
        print('footprint',a,b,radius,flush=True)
        q=q[:q.index('q3c_radial_query')]+f'q3c_radial_query(ra,dec,{a:.8f},{b:.8f},{radius:.8f}) '+q[q.index('and mjd between'):]
        raw=nsc(q,timeout=250)
        if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=60000:raise ValueError(raw[:120])
        write(p,raw)
        print('rows',raw.count(b'\n')-1,flush=True)
        time.sleep(104)
