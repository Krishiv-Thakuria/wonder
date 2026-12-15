"""Measure and verify contaminating tracks in four further NSC fields."""
from reflex_trails import motion,solve,dest
from reflex_inject import calibrate,read,bands,store
from sky import vec,AS,norm,elements
from ztf_extra import cols
import pandas as pd,numpy as np,json,argparse
tiles=range(11,15)
def path(key):return store/('reflex-extra-'+key+'.csv')
def freeze():
    stats=[]
    for k in tiles:
        w=dest/f'{k:02d}'
        s=json.loads((w/'stats.json').read_text())
        t=json.loads((w/'further.json').read_text())
        for key in ['counts','predictions','hits']:
            for j,z in enumerate(s.pop(key)):s[key+str(j)]=z
        s.update(nearby=t['rows'],visits=t['exposures'],tested=t['pred'])
        for j,z in enumerate(t['hits']):s['extra'+str(j)]=z
        stats.append(s)
    pd.DataFrame(stats).to_csv(path('counts'),index=False)
    for key in ['fits','positions','seeds','trails','streaks']:
        pd.concat([pd.read_csv(dest/f'{k:02d}'/(key+'.csv')).assign(tile=k) for k in tiles],
           ignore_index=True).to_csv(path(key),index=False)
def load(key):return pd.read_csv(path(key))
def check(full=False):
    stats,a,b,seeds,t,d=map(load,['counts','fits','positions','seeds','trails','streaks'])
    print('counts',stats.sum().to_dict(),flush=True)
    assert len(a)==stats.solutions.sum()==182
    for r in t.itertuples():
        y=d[(d.tile==r.tile)&d.id.isin(r.ids.split())].sort_values('mjd')
        assert len(y)==r.n
        anchor=next(y[y.id==r.anchor].itertuples())
        q=list(motion(y,anchor))
        assert any((p['ids']==r.ids) and abs(r.speed-p['speed'])<.001 and abs(r.rms-p['rms'])<.001 for p in q)
    g=b.merge(t,on='tile')
    c=g[g.id==g.anchor].merge(a[['tile','trial','H','q','r','epoch']+cols],on=['tile','trial'])
    for length in [3,4,5,8]:
        z=c[c.n>=length]
        print('length',length,'tracks',z.ids.nunique(),'paths',len(z.drop_duplicates(['tile','trial'])))
    print('longest',t.n.max(),'fastest',t.speed.max())
    target=(13,37851)
    misses=[]
    tested=0
    for k,j in a[['tile','trial']].values.astype(int):
        y=b[(b.tile==k)&(b.trial==j)].sort_values('mjd')
        r=a[(a.tile==k)&(a.trial==j)].iloc[0]
        z=c[(c.tile==k)&(c.trial==j)&(c.n>=5)]
        if not full and (k,j)!=target and not len(z):continue
        s=seeds[(seeds.tile==k)&(seeds.trial==j)].iloc[0]
        f=solve(y,s)
        assert abs(f.rms-r.rms)<.0002
        tested+=1
        for row in z.itertuples():
            h=d[(d.tile==k)&d.id.isin(row.ids.split())].sort_values('mjd')
            rd,_,_=f.predict(h.mjd.to_numpy(),'W84')
            e=AS*norm(vec(*rd.T)-vec(h.ra,h.dec))
            miss=max(e)
            misses.append(miss)
            if row.n>=14:print('trail',k,j,row.anchor,row.n,round(row.speed,3),round(miss,3),flush=True)
        if (k,j)!=target:continue
        image=read(store/'reflex-13-37851-771853.npz')
        h=image[0]
        utc=h['mjd_obs']+h['exptime']/172800.
        assert min(abs(y.mjd-utc))>5.
        rd,cov,_=f.predict(np.array([utc]),'W84')
        print('image prediction',f.rms,elements(f.state)['r'],r.H,utc,rd,np.sqrt(np.linalg.eigvalsh(cov)[0,1]),flush=True)
        result,inj=calibrate(image,rd[0],y.V.median()-bands[h['filter']])
        assert result['sn']<1 and sum(inj[:,1]>5)==80
    print('checked',tested,'fits. Range of worst disagreements in arcsec',min(misses),max(misses),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--all',action='store_true')
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    check(a.all)
