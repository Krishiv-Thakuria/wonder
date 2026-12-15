"""Retest repeated-season links with the individual alerts and measured brightness."""
from ztf_appulse import *
from daily_next import root as latest
from proximity import state
where=root/'edge-groups'/'r34'
def freeze(stop):
    stats=[];tracks=[];points=[]
    for i in range(stop):
        w=where/f'{i:03d}'
        p=w/'stats.json'
        if not p.exists():continue
        s=json.loads(p.read_text())
        for k in ['hits','counts']:
            a=s.pop(k)
            for j,v in enumerate(a):s[k+str(j)]=v
        stats.append(s)
        if not s['solutions']:continue
        tracks.append(pd.read_csv(w/'orbits.csv').drop(columns=['H','dV']).assign(tile=i))
        points.append(pd.read_csv(w/'positions.csv').drop(columns=['V']).assign(tile=i))
    s=pd.DataFrame(stats)
    a=pd.concat(tracks,ignore_index=True)
    d=pd.concat(points,ignore_index=True)
    ids=sorted(d.id.unique())
    print('cones orbits groups',len(s),len(a),len(ids),flush=True)
    if (root/'stop').exists() or (ROOT/'halt').exists():return
    t=photometry(ids)
    assert set(ids)==set(t.oid)
    catalog=Catalog(latest)
    known=[]
    for label in sorted(set(a.loc[a.sep<10,'nearest'])):
        k=np.flatnonzero(catalog.name==label).item()
        known.append(dict(name=label,epoch=catalog.t[k],**dict(zip(cols,state(catalog,k)))))
    for j,q in dict(counts=s,arcs=a,means=d,alerts=t,known=pd.DataFrame(known)).items():
        q.to_csv(saved/f'ztf-edges-{j}.csv',index=False)
def run():
    s,a,d,t=[pd.read_csv(saved/f'ztf-edges-{j}.csv') for j in ('counts','arcs','means','alerts')]
    assert s.solutions.sum()==len(a) and s.tile.is_unique
    print('cones',len(s),'totals',s.drop(columns='tile').sum().to_dict(),flush=True)
    print('unique',d.id.nunique(),t.candid.nunique(),len(t))
    known=pd.read_csv(saved/'ztf-edges-known.csv').set_index('name')
    dup=t[t.candid.duplicated(keep=False)]
    assert (dup.groupby('candid')[['ra','dec','mjd']].nunique()==1).all().all()
    assert set(t.oid)==set(d.id)
    print('different alert counts',d.loc[d.id.map(t.oid.value_counts())!=d.ndet,'id'].unique())
    out=[]
    for _,r in a.iterrows():
        p=d[(d.tile==r.tile)&d.id.isin(r.ids.split())].sort_values('mjd')
        assert len(p)==r.members
        x=t[t.oid.isin(p.id)].sort_values('mjd')
        assert len(x)>=p.ndet.sum()
        y=x.drop_duplicates('candid').copy()
        y['V']=y.magpsf+y.fid.map({1:-.43,2:.32,3:.55})
        f=Fit(y.mjd,site,y.ra,y.dec,.18,epoch=r.epoch,limits=(58000.,61600.)).solve(r[cols].to_numpy(float))
        e=elements(f.state)
        rd=f.predict(y.mjd.to_numpy(),site)[0]
        actual=vec(y.ra,y.dec)
        expected=vec(*rd.T)
        err=np.nan
        if r.nearest in known.index:
            k=known.loc[r.nearest]
            h=Fit(y.mjd,site,y.ra,y.dec,.18,epoch=k.epoch,limits=(58000.,61600.))
            pred=h.evaluate(k[cols].to_numpy(float),h.t,h.obs)[0]
            err=max(norm(pred-actual)*AS)
        reverse=0
        for oid,k in y.groupby('oid').indices.items():
            i,j=k[0],k[-1]
            reverse+=float((actual[j]-actual[i])@(expected[j]-expected[i]))<0
        out.append(dict(tile=r.tile,trial=r.trial,label=r.nearest,sep=r.sep,hold=r.hold,
                        n=len(y),groups=len(p),years=r.seasons,r=e['r'],V=y.V.median(),dV=np.ptp(y.V),
                        rms=f.rms,prior_max=err,maxdev=norm(f.res).max(),reversed=reverse))
    b=pd.DataFrame(out)
    print(b.round(3).to_string(index=False))
    return b
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',type=int)
    a=p.parse_args()
    if a.freeze:freeze(a.freeze)
    run()
