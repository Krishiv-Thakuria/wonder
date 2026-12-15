"""Repeat the eight-field Rubin linkage checks and 2017 DECam image test."""
from reflex_trails import motion,solve,dest
from reflex_mosaic import folder,bands
from sky import vec,AS,norm,elements
from pathlib import Path
import pandas as pd,numpy as np,json,argparse
import reflex_chiptest as chip
from reflex_calibration import standards,inject
tiles=[19,20,21,22,23,24,33,34]
archive=Path('measurements')/'reflex-eight'
tag='22-679801'
def freeze():
    archive.mkdir(exist_ok=True)
    stats=[]
    for k in tiles:
        w=dest/f'{k:02d}'
        s=json.loads((w/'stats.json').read_text())
        t=json.loads((w/'further.json').read_text()) if s['solutions'] else dict(rows=0,exposures=0,pred=0,hits=[0]*9)
        for key in ['counts','predictions','hits']:
            for j,z in enumerate(s.pop(key)):s[key+str(j)]=z
        s.update(nearby=t['rows'],visits=t['exposures'],tested=t['pred'])
        for j,z in enumerate(t['hits']):s['extra'+str(j)]=z
        stats.append(s)
    pd.DataFrame(stats).to_csv(archive/'counts.csv',index=False)
    for key in ['fits','positions','seeds','trails','streaks','further']:
        files=[(k,dest/f'{k:02d}'/(key+'.csv')) for k in tiles]
        pd.concat([pd.read_csv(p).assign(tile=k) for k,p in files if p.exists()],
           ignore_index=True).to_csv(archive/(key+'.csv'),index=False)
def load(key):return pd.read_csv(archive/(key+'.csv'))
def check(full,images):
    stats,a,b,seeds,t,d,h=map(load,['counts','fits','positions','seeds','trails','streaks','further'])
    print('counts',stats.sum().to_dict(),flush=True)
    assert len(a)==stats.solutions.sum()
    print('fits',len(a),'unique sets',len(set(tuple(sorted(y.id)) for _,y in b.merge(a[['tile','trial']],on=['tile','trial']).groupby(['tile','trial']))))
    for r in t.itertuples():
        y=d[(d.tile==r.tile)&d.id.isin(r.ids.split())].sort_values('mjd')
        assert len(y)==r.n
        anchor=next(y[y.id==r.anchor].itertuples())
        q=list(motion(y,anchor))
        assert any((p['ids']==r.ids) and abs(r.speed-p['speed'])<.001 and abs(r.rms-p['rms'])<.001 for p in q)
    g=b.merge(t,on='tile')
    c=g[g.id==g.anchor].merge(a[['tile','trial','H']],on=['tile','trial'])
    for length in [3,4,5]:
        z=c[c.n>=length]
        print('length',length,'tracks',z.ids.nunique(),'paths',len(z.drop_duplicates(['tile','trial'])))
    print('independent',h[(h.sep<1.5)&(h.dv<1.1)].groupby('control').size().reindex(range(9),fill_value=0).tolist())
    misses=[]
    tested=0
    table=load(tag) if images else pd.DataFrame(columns=['trial'])
    phot=[]
    if images:stars=standards(archive,tag)
    for k,j in a[['tile','trial']].values.astype(int):
        y=b[(b.tile==k)&(b.trial==j)].sort_values('mjd')
        r=a[(a.tile==k)&(a.trial==j)].iloc[0]
        z=c[(c.tile==k)&(c.trial==j)]
        obs=table[table.trial==j] if k==22 else table.iloc[:0]
        if not full and not len(obs) and not len(z):continue
        s=seeds[(seeds.tile==k)&(seeds.trial==j)].iloc[0]
        f=solve(y,s)
        assert abs(f.rms-r.rms)<.0002
        tested+=1
        for row in z.itertuples():
            u=d[(d.tile==k)&d.id.isin(row.ids.split())].sort_values('mjd')
            rd,_,_=f.predict(u.mjd.to_numpy(),'W84')
            miss=max(AS*norm(vec(*rd.T)-vec(u.ra,u.dec)))
            misses.append(miss)
            if row.n>=5:print('trail',k,j,row.anchor,row.n,round(row.speed,3),round(miss,3),flush=True)
        for x in obs.itertuples():
            rd,cov,_=f.predict(np.array([x.mid]),'W84')
            assert AS*norm(vec(*rd[0])-vec(x.ra,x.dec))<.003
            assert abs(np.sqrt(np.linalg.eigvalsh(cov)[0,1])-x.sigma)<.005
            gap=min(abs(y.mjd-x.mid))
            assert gap>.55
            with np.load(archive/(tag+'.npz')) as data:
                val,peak,expect,sites=inject(x,data[x.key].astype(float),y.V.median()-bands[x.filter],stars)
            phot.append(dict(trial=j,gap=gap,r=r.r,H=r.H,center=val,peak=peak,n=sum(stars.key==x.key),expected=expect,
                total=len(sites),before=sum(sites[:,0]>5),recovered=sum(sites[:,1]>5),fainter=sum(sites[:,2]>5)))
    print('checked',tested,'fits. Range of worst disagreements in arcsec',min(misses),max(misses),flush=True)
    if images:
        p=pd.DataFrame(phot)
        print(p.round(3).to_string(index=False))
        return p
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--all',action='store_true')
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--catalog-only',action='store_true')
    a=p.parse_args()
    chip.stored=archive
    if a.freeze:
        freeze()
        if not a.catalog_only:chip.freeze(tag)
    b=check(a.all,not a.catalog_only)
    if b is not None:
        if a.freeze:b.to_csv(archive/'recovery.csv',index=False)
        else:np.testing.assert_allclose(b,load('recovery'),atol=.002)
