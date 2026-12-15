"""Follow the wider 60 au search by testing the motions on each input night."""
from four_years import *
from four_external import fit,chi2
from four_rank import collect
from pathlib import Path
saved=Path('measurements')
areas=['galactic-4600-60','outer-4120-60','fields-4470-60']
def extract():
    ex=all_visits()
    scans=[]
    positions=[]
    objects=[]
    close=[]
    for tag in areas:
        logs,sol=collect(base/tag)
        scans.append(logs.assign(label=tag))
        for _,r in sol.iterrows():
            i=int(r.tile)
            area=tag.split('-')[0]
            d,region=source('' if area=='fields' else area,i,ex)
            mask=d.id.isin(r.ids.split())
            b=d[mask].copy()
            assert len(b)==r.members
            key=f'{area}-{i:03d}-{r.case}'
            objects.append(dict(r,key=key))
            positions.append(b.assign(key=key))
            tree=cKDTree(vec(d.ra,d.dec))
            for u in b.itertuples():
                ids=tree.query_ball_point(vec(u.ra,u.dec),30./AS)
                a=d.iloc[ids].copy()
                a['dt']=(a.mjd-u.mjd)*24.
                a=a[(abs(a.dt)<2)&(abs(a.dt)>.01)]
                if len(a):close.append(a.assign(key=key,parent=u.id))
    for kind,data in [('stats',pd.concat(scans)),('orbits',pd.DataFrame(objects)),('positions',pd.concat(positions)),('neighbors',pd.concat(close))]:
        data.to_csv(saved/f'close-{kind}.csv',index=False)
def run():
    def read(label):return pd.read_csv(saved/f'close-{label}.csv')
    stats=read('stats')
    print(stats.groupby('label').size().to_dict(),stats.drop(columns=['tile','label']).sum().to_dict())
    b=read('positions')
    a=read('neighbors')
    report=[]
    for _,r in read('orbits').iterrows():
        d=b[b.key==r.key].sort_values('mjd')
        g=fit(d,r)
        assert abs(g.rms-r.rms)<.0003
        v=np.maximum(d.raerr,d.decerr).to_numpy()**2+.15**2
        w=g.__class__(d.mjd,site,d.ra,d.dec,np.sqrt(v),epoch=r.epoch).solve(g.state)
        p=chi2.sf(w.chi2,2*len(d)-6)
        print('trial',r.key,'r',round(r.r,2),'rms',round(g.rms,3),'p15',round(p,5),'V',round(d.V.median(),2),flush=True)
        for t in d.itertuples():
            q=a[(a.key==r.key)&(a.parent==t.id)].copy()
            if not len(q):continue
            q['sep']=AS*norm(vec(q.ra,q.dec)-vec(t.ra,t.dec))
            q['speed']=q.sep/abs(q.dt)
            rd,c,_=g.predict(np.r_[t.mjd,q.mjd.values],site)
            predicted=AS*norm(vec(*rd[1:].T)-vec(*rd[0]))
            q['expected']=predicted/abs(q.dt)
            q['dV']=abs(q.V-t.V)
            for h in q[(q.speed<120)&(q.dV<.83)].sort_values('sep').head(2).itertuples():
                rec=dict(key=r.key,id=t.id,other=h.id,exp1=t.expnum,exp2=h.expnum,dt=h.dt,sep=h.sep,
                         actual=h.speed,expected=h.expected,dV=h.dV,member=h.id in set(d.id))
                report.append(rec)
    x=pd.DataFrame(report)
    print('pairs',len(x))
    print(x.sort_values('sep').head(18).round(4).to_string(index=False))
    return x
def linear():
    from sky import basis
    d=pd.read_csv(saved/'close-positions.csv')
    a=pd.read_csv(saved/'close-neighbors.csv')
    for label,parent in [('fields-053-0','97030_12582'),('fields-073-1','107553_9491'),('fields-073-1','107553_9784')]:
        u=d[(d.key==label)&(d.id==parent)].iloc[0]
        q=a[(a.key==label)&(a.parent==parent)]
        q=q[abs(q.V-u.V)<.60]
        q=q[AS*norm(vec(q.ra,q.dec)-vec(u.ra,u.dec))<3.]
        b=pd.concat([pd.DataFrame([u]),q],ignore_index=True).sort_values('mjd')
        assert len(b)==3 and b.expnum.nunique()==3
        v=vec(b.ra,b.dec)
        y=AS*(v-v[1])@basis(v[1])[:2].T
        t=24.*(b.mjd.to_numpy()-u.mjd)
        velocity,shift=np.linalg.lstsq(np.stack([t,np.ones_like(t)],axis=1),y,rcond=None)[0]
        miss=norm(y-t[:,None]*velocity-shift)
        print('triplet',label,parent,b.expnum.tolist(),'speed',norm(velocity),'RMS',np.mean(miss**2)**.5,'vector',velocity)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    arg=p.parse_args()
    if arg.freeze:extract()
    x=run()
    if arg.freeze:x.to_csv(saved/'close-motion.csv',index=False)
    linear()
