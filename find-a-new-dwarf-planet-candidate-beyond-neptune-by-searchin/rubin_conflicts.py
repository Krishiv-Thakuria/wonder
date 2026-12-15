"""Reproduce the four apparent distant fits and measure their conflicting exposures."""
from rubin_verify import *
from pathlib import Path

w=area/'optimized1'
saved=Path('measurements')

def freeze():
    x=data()
    allfit=[]
    points=[]
    raw=[]
    for n,k in targets[:-1]:
        d,p=candidate(w,n,k)
        z=x[x.measurement_id.isin(d.measurement_id)]
        assert len(z)==len(d)
        allfit.append(dict(track=n,case=k,**p.drop(labels=['track']).to_dict()))
        points.append(z.assign(track=n,case=k))
        raw.append(x[x.oid.isin(z.oid)])
        nearby=pd.read_csv(w/f'check-{n}-{k}.csv.gz')
        raw.append(x[x.measurement_id.isin(nearby.measurement_id)])
    pd.DataFrame(allfit).to_csv(saved/'cosmos-four-fits.csv',index=False)
    pd.concat(points,ignore_index=True).to_csv(saved/'cosmos-four-input.csv',index=False)
    pd.concat(raw,ignore_index=True).drop_duplicates('measurement_id').sort_values('utc').to_csv(saved/'cosmos-four-restored.csv',index=False)
    m=pd.read_csv(area/'earlier-motion.csv')
    a=pd.read_csv(area/'earlier-positions.csv.gz')
    m.to_csv(saved/'cosmos-trail-motions.csv',index=False)
    a.to_csv(saved/'cosmos-trail-inputs.csv',index=False)

def check():
    params=pd.read_csv(saved/'cosmos-four-fits.csv')
    d=pd.read_csv(saved/'cosmos-four-input.csv')
    raw=pd.read_csv(saved/'cosmos-four-restored.csv')
    for j,p in params.iterrows():
        n,k=int(p.track),int(p['case'])
        x=d[(d.track==n)&(d.case==k)].reset_index(drop=True)
        g,q=evaluate(x,p)
        if n==75:
            s=raw[raw.oid==313853517611139090]
            r=x[x.oid==313853517611139090].iloc[0]
            dr=AS*norm(vec(s.ra,s.dec)-vec(r.ra,r.dec))
            print('repeat',n,k,'exposures',len(s),'median',np.median(dr),'dates',s.utc.astype(int).nunique(),
                'span',np.ptp(s.utc),'fraction inside 0.4',np.mean(dr<.4))
            assert s.utc.astype(int).nunique()>=7 and np.median(dr)<.15
        else:
            day=61096 if n==38 else 61060
            z=offset(g,raw[raw.utc.astype(int)==day])
            a=z[z.err<(2.2 if n==38 else 7.)]
            v,rms,hours,travel=assess(a)
            u=g.predict(a.utc.values,'X05')[0]
            model=assess(a.assign(ra=u[:,0],dec=u[:,1]))[0]
            print('fast',n,k,'used',sum(a.measurement_id.isin(x.measurement_id)),'total',len(a),'rate',v,'rms',rms,
                  'hours',hours,'distance',travel,'expected',model)
            assert len(a)>=8 and v>25. and model<4. and rms<.12 and travel>3.5

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    check()
