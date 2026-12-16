"""Retrieve DR2 detections via nearby short-lived objects and their constituent measurement IDs."""
from canfind_recover import *
from decam_colorid import measure
def search(q):
    terms=[]
    for r in q.itertuples():
        d=(6.+1.45*r.span*r.speed)/3600.
        terms.append(f'(q3c_radial_query(ra,dec,{r.ra:.8f},{r.dec:.8f},{d:.8f}) and mjd between {r.mjd-.421:.7f} and {r.mjd+.421:.7f})')
    return 'select id,ra,dec,mjd,ndet,deltamjd,flags from nsc_dr2.object where ('+' or '.join(terms)+') and ndet<35 limit 8000'
def near(q,z):
    a=[]
    for r in q.itertuples():
        d=z[abs(z.mjd-r.mjd)<r.span/24.+.009].copy()
        v=vec(r.ra,r.dec)
        xy=AS*(vec(d.ra,d.dec)-v)@basis(v)[:2].T
        d['res']=norm(xy-24*(d.mjd.to_numpy()-r.mjd)[:,None]*np.array([r.vx,r.vy]))
        d['track']=r.id
        a.append(d[d.res<2.8])
    return pd.concat(a)
def live(q,start):
    for k in range(start,len(q),18):
        w=folder/f'cones-{k}'
        w.mkdir(exist_ok=True)
        d=q.iloc[k:k+18]
        p=w/'targets.csv'
        if p.exists():assert list(pd.read_csv(p).id)==list(d.id)
        else:d.to_csv(p,index=False)
        if (w/'measure.csv.gz').exists():continue
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        dest=w/'objects.csv.gz'
        if not dest.exists():
            raw=nsc(search(d),timeout=170)
            if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=8000:raise ValueError(raw[:115])
            write(dest,raw)
        z=pd.read_csv(dest)
        a=near(d,z).drop_duplicates('id')
        print(k,len(z),len(a),a.ndet.sum(),a.track.nunique(),flush=True)
        if len(a)>160:raise ValueError('split')
        if len(a):
            time.sleep(39)
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            m=measure(a,w)
            if m is None:return
        time.sleep(87)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    y=pd.read_csv(folder/'nominal.csv')
    pairs=pd.read_csv(folder/'pairs.csv')
    priority=[250144,265937,47561,49810,403486,403487,152374,152376,198105,198106,225764,225765,155606,155607]
    d=pd.read_csv(folder/'projected.csv.gz').set_index('id',drop=False)
    ids=list(dict.fromkeys(priority+pairs.id.tolist()+pairs.second.tolist()+order(y).id.tolist()))
    live(d.loc[ids],p.parse_args().start)
