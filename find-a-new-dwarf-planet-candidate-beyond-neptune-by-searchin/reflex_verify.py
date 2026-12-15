"""Replay moving foreground fits without using any catalog prediction as an input."""
from reflex_other import load
from reflex_inner import ephemeris
from reflex_alias import *
from pathlib import Path
saved=Path('measurements')
labels={1:'2021 TW219',3:'2005 TH64',5:'2026 QO6'}
def freeze():
    rows=[];states=[]
    for i,name in labels.items():
        r,d=load(i)
        j=pd.read_csv(out/f'{i}-inner.csv')
        assert set(j.measurement_id)==set(d.measurement_id)
        r=r.to_dict()
        r.update(label=name)
        states.append(r)
        cols_used=['measurement_id','oid','utc','ra','dec','V','visit','band','anchor','jplra','jpldec']
        rows.append(j[cols_used].assign(group=i,name=name))
    pd.concat(rows,ignore_index=True).to_csv(saved/'reflex-foreground.csv',index=False)
    pd.DataFrame(states).to_csv(saved/'reflex-foreground-states.csv',index=False)
def model(d,r):
    return Fit(d.utc,'X05',d.ra,d.dec,.105,epoch=r.epoch,limits=(61000.,61600.)).solve(r[cols].to_numpy(float))
def run():
    d=pd.read_csv(saved/'reflex-foreground.csv')
    a=pd.read_csv(saved/'reflex-foreground-states.csv')
    z=pd.read_csv(saved/'reflex-rubin.csv')
    allids=set(z.measurement_id)
    assert allids==set(d.loc[d.anchor&d.group.isin([1,3]),'measurement_id'])
    assert not d.measurement_id.duplicated().any()
    for _,r in a.iterrows():
        b=d[d.group==r.anchor].sort_values('utc')
        assert set(b.measurement_id)==set(map(int,r.ids.split()))
        assert b.utc.astype(int).nunique()==4
        # The foreground hypothesis was selected from these visits.
        # The JPL positions were fetched separately and never fitted.
        f=model(b,r)
        e=elements(f.state)
        assert abs(f.rms-r.rms)<.0001 and e['r']<3
        err=AS*norm(vec(b.ra,b.dec)-vec(b.jplra,b.jpldec))
        axis=basis(vec(b.ra,b.dec))[:,:2]
        shift=AS*np.einsum('nij,nj->ni',axis,vec(b.ra,b.dec)-vec(b.jplra,b.jpldec))
        delta=norm(shift-shift.mean(axis=0))
        train=b.measurement_id.isin(list(map(int,r.training.split())))
        u=b[~train]
        g=model(b[train],r)
        p=g.predict(u.utc.to_numpy(),'X05')[0]
        extra=norm(vec(*p.T)-vec(u.ra,u.dec))*AS
        assert abs(extra.max()-r.worst)<.02
        # Completely omit a UTC night at a time as a stronger cross-check.
        omission=[]
        for day,x in b.groupby(b.utc.astype(int)):
            h=model(b.drop(x.index),r)
            pred,cov,_=h.predict(x.utc.to_numpy(),'X05')
            omission.extend(AS*norm(vec(*pred.T)-vec(x.ra,x.dec)))
        print(r.label,len(b),'days r a e rms',np.round([np.ptp(b.utc),e['r'],e['a'],e['e'],f.rms],5),
            'JPL median max scatter',np.round([np.median(err),max(err),max(delta)],4),
            'additional count worst',len(u),round(max(extra),4),'full night worst',round(max(omission),4),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    run()
