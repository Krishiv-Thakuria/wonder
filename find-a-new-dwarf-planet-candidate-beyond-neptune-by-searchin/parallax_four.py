"""Test three ZTF visits against every other grouped visit in each queried field."""
from parallax_z import *
from ztf_extra import build as forecasts,match as additional,cols
from ztf_pluto import separation
from orbit import Fit
from sky import elements
import json
def inputs(i):
    f=folder/f'{i:03d}'
    x=pd.read_csv(f/'seeds.csv.gz')
    d,y=z.measure(i)
    a=z.select(d)
    b=filter_known(i,a[separation(a)>1.5].copy())
    assert list(x.ids)==[' '.join(u) for u in b.id.to_numpy()[x[keys3].values]]
    return x,b,d,y
def follow(i,fn):
    f=folder/f'{i:03d}'
    x,b,d,y=inputs(i)
    # The predictor accepts four excluded timestamps. Duplicating a
    # timestamp leaves exactly the three input nights excluded.
    x['l']=x.k
    h,v=additional(fn,d,x,z.grid()[i],f,window=3300.,station='I41',seeds=b)
    if len(h):
        h=h[h.sep<2.0].copy()
        h['dV']=abs(d.V.values[h.member]-np.median(b.V.values[x[keys3].values[h.trial]],axis=1))
        h.to_csv(f/'extra.csv.gz',index=False)
        h=h[h.dV<1.3]
    counts=[0]*9
    if len(h):counts=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
    print('forecast',i,len(x),v.tolist(),counts,flush=True)
    results=[]
    done=set()
    if len(h):
        u=h[h.control==0]
        for j in u.groupby('trial').size().sort_values(ascending=False).index:
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            s=x.iloc[j]
            ids=s.ids.split()
            if any(set(ids)<=k for k in done):continue
            extra=list(u[u.trial==j].sort_values('sep').id)
            allids=ids+extra
            if len(allids)>9:
                # Avoid repeating hundreds of omissions on a known orbit.
                allids=ids+extra[:6]
            t=y[y.oid.isin(allids)].drop_duplicates('candid').sort_values('mjd').copy()
            if t.oid.nunique()<4 or t.mjd.astype(int).nunique()<4:continue
            try:
                g=Fit(t.mjd,'I41',t.ra,t.dec,.20,epoch=s.epoch,limits=(58000.,61600.)).solve(s[cols].to_numpy(float))
                if g.rms>.49 or elements(g.state)['a']<=0:continue
                rd,c,_=g.predict(d.mjd.to_numpy(),'I41')
                ds=AS*norm(vec(*rd.T)-vec(d.ra,d.dec))
                use=d[ds<1.2].copy()
                if len(use)<4:continue
                p=y[y.oid.isin(use.id)].drop_duplicates('candid').sort_values('mjd').copy()
                f2=Fit(p.mjd,'I41',p.ra,p.dec,.20,epoch=s.epoch,limits=(58000.,61600.)).solve(g.state)
                if f2.rms>.45 or elements(f2.state)['a']<=0:continue
                e=elements(f2.state)
                first=p.iloc[0]
                label,sep=cat.near(first.mjd,'I41',first.ra,first.dec,1)[0]
                done.add(frozenset(use.id))
                print('solution',i,j,len(p),len(use),round(f2.rms,3),'r',round(e['r'],2),label,sep,flush=True)
                results.append(dict(tile=i,trial=int(j),ids=' '.join(use.id),n=len(p),days=np.ptp(p.mjd),rms=f2.rms,
                              epoch=s.epoch,**dict(zip(cols,f2.state)),**e,nearest=label,sep=sep))
            except (ValueError,np.linalg.LinAlgError,OverflowError):continue
    if results:
        o=pd.DataFrame(results)
        o.to_csv(f/'fitted.csv',index=False)
        y[y.oid.isin(' '.join(o.ids).split())].to_csv(f/'members.csv',index=False)
    (f/'extra.json').write_text(json.dumps(dict(tile=i,sets=len(x),pred=v.tolist(),hits=counts,results=len(results))))
def run_check(minutes):
    global cat
    cat=Catalog(root)
    fn=forecasts(folder)
    end=time.monotonic()+minutes*60.
    while True:
        for p in sorted(folder.glob('???/stats.json')):
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            if (p.parent/'extra.json').exists() or not (p.parent/'seeds.csv.gz').exists():continue
            follow(int(p.parent.name),fn)
        if time.monotonic()>end:return
        time.sleep(51.)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run_check(p.parse_args().minutes)
