"""Use the entire short-arc family to find additional visits within a season."""
from canfind_profile import *
def plan(ex,x,s):
    y=ex[(AS*norm(vec(ex.ra,ex.dec)-vec(x.ra.mean(),x.dec.mean()))<3600*3.4)&(abs(ex.mjd-x.mjd.mean())<155.)].copy()
    t=y.mjd.to_numpy()+y.exptime.to_numpy()/172800.
    v=predict(s.iloc[::4][statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    pos=unit(v.mean(axis=0))
    w=AS*norm(v-pos).max(axis=0)
    sep=AS*norm(pos-vec(y.ra,y.dec))
    z=y.assign(delta=t-x.mjd.mean(),radius=w,sep=sep/3600,night=(t-.6).astype(int),mid=t)
    z['pra'],z['pdec']=lonlat(pos)
    z=z[(sep-w<3920)&(w<190)&~z.night.isin((x.mjd-.6).astype(int))].copy()
    return z
def search(x):
    terms=[]
    for r in x.itertuples():
        d=(r.radius+4.2)/3600.
        terms.append(f'(q3c_radial_query(ra,dec,{r.pra:.8f},{r.pdec:.8f},{d:.8f}) and mjd between {r.mjd-.035:.7f} and {r.mjd+.035:.7f})')
    return 'select id,ra,dec,mjd,ndet,deltamjd,flags from nsc_dr2.object where ('+' or '.join(terms)+') and ndet<35 limit 8000'
def live():
    ex=all_visits()
    m=measurements(folder/'cones-0',ex)
    for a,b in pairs:
        x=m[m.track.isin([a,b])]
        s=pd.read_csv(folder/f'profile-{a}.csv.gz')
        y=plan(ex,x,s)
        if not len(y):continue
        w=folder/f'extra-{a}'
        w.mkdir(exist_ok=True)
        print('other',a,len(y),y.night.nunique(),flush=True)
        y.to_csv(w/'plan.csv',index=False)
        if (w/'measure.csv.gz').exists():continue
        parts=[]
        for i in range(0,len(y),20):
            p=w/f'objects-{i}.csv.gz'
            if (folder/'stop').exists() or (ROOT/'halt').exists():return
            if not p.exists():
                raw=nsc(search(y.iloc[i:i+20]),timeout=176)
                if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=8000:raise ValueError(raw[:150])
                write(p,raw)
                time.sleep(53)
            parts.append(pd.read_csv(p))
        d=pd.concat(parts).drop_duplicates('id')
        print('objects',a,len(d),d.ndet.sum(),flush=True)
        if len(d) and len(d)<=155:
            z=measure(d,w)
            if z is None:return
            time.sleep(63)
if __name__=='__main__':live()
