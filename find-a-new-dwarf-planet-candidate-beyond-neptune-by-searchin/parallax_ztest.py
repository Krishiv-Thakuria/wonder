"""Audit the 18-field three-season search using complete nights and unique ZTF detections."""
from parallax_omit import *
from proximity import state
from pathlib import Path
saved=Path('measurements')
def freeze(stop):
    arcs=[];counts=[];detections=[]
    for i in range(stop):
        w=folder/f'{i:03d}'
        s=json.loads((w/'stats.json').read_text())
        for k,v in enumerate(s.pop('counts')):s['step'+str(k)]=v
        u=json.loads((w/'extra.json').read_text())
        for k in ['pred','hits']:
            for j,n in enumerate(u[k]):s[k+str(j)]=n
        s['results']=u['results']
        counts.append(s)
        if not s['results']:continue
        a=pd.read_csv(w/'fitted.csv')
        y=pd.read_csv(w/'members.csv').assign(tile=i)
        x=pd.read_csv(w/'seeds.csv.gz')
        a['seed']=x.ids.to_numpy()[a.trial]
        arcs.append(a)
        detections.append(y)
    s=pd.DataFrame(counts)
    a=pd.concat(arcs,ignore_index=True)
    d=pd.concat(detections,ignore_index=True)
    states=[]
    cat=Catalog(root)
    for name in sorted(set(a.nearest[a.sep<10])):
        i=np.flatnonzero(cat.name==name).item()
        states.append(dict(name=name,epoch=cat.t[i],**dict(zip(cols,state(cat,i)))))
    for k,t in dict(counts=s,arcs=a,alerts=d,known=pd.DataFrame(states)).items():
        t.to_csv(saved/f'ztf-parallax-{k}.csv',index=False)
def test():
    s,a,d,known=[pd.read_csv(saved/f'ztf-parallax-{k}.csv') for k in ['counts','arcs','alerts','known']]
    print('counts',s.sum().to_dict(),flush=True)
    other=s[~s.tile.isin(a.tile[a.sep<10])]
    print('noncontrol',len(other),other.filter(regex='^hits').sum().to_list())
    assert s.results.sum()==len(a)
    assert (d.groupby('candid')[['ra','dec','mjd']].nunique().max()==1).all()
    known=known.set_index('name')
    unknown=[]
    confirmed=[]
    for j,r in a.iterrows():
        x=d[(d.tile==r.tile)&d.oid.isin(r.ids.split())].copy()
        b=x.drop_duplicates('candid').sort_values('mjd').copy()
        assert len(b)==r.n
        b['night']=b.mjd.astype(int)
        g=Fit(b.mjd,'I41',b.ra,b.dec,.20,epoch=r.epoch,limits=(58000.,61600.)).solve(r[cols].to_numpy(float))
        assert abs(g.rms-r.rms)<.0001
        if r.sep<10:
            y=known.loc[r.nearest]
            f=Fit(b.mjd,'I41',b.ra,b.dec,.20,epoch=y.epoch,limits=(58000.,61600.))
            pos=f.evaluate(y[cols].to_numpy(float),f.t,f.obs)[0]
            delta=AS*norm(pos-f.v)
            print(r.tile,r.trial,r.nearest,len(b),'max prior',max(delta),flush=True)
            confirmed.append(b.assign(gap=delta))
            continue
        # Keep complete UTC nights together even if multiple alerts share
        # the same detection or a night spans multiple broker identifiers.
        o,g=omit(b,r,sig=.20,key='night')
        print(r.tile,r.trial,'input alerts / unique / nights',len(x),len(b),len(o),
              'rms r maxhold',np.round([g.rms,r.r,max(o.miss)],3),flush=True)
        unknown.append(dict(tile=r.tile,n=len(b),nights=len(o),rms=g.rms,maxmiss=max(o.miss),maxerr=max(o.miss/o.sigma)))
    q=pd.DataFrame(unknown)
    m=pd.concat(confirmed).drop_duplicates('candid')
    print('controls',len(m),'max gap',m.gap.max())
    print('untagged',q.sum().to_dict(),'minimum worst hold',q.maxmiss.min())
    return q
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',type=int)
    a=p.parse_args()
    if a.freeze:freeze(a.freeze)
    test()
