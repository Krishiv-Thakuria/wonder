"""A held-night recovery of 2025 NM547 and four controls with prior alert matches."""
import argparse
from rubin_brightcheck import *
from rubin_within_prior import here,cols,np,Fit,AS,vec,norm
from xmm_candidates import unpack,tag
from rubin_prior import sources

keys=['030-1-0','030-0-0','045-0-1','045-0-2','045-1-0']
def freeze():
    for kind in ['old','initial','detections']:
        x=pd.concat([pd.read_csv(area/'prior'/f'{k}-{kind}.csv') for k in keys],ignore_index=True)
        x.to_csv(here/f'nm-{kind}.csv',index=False)
    counts=[]
    for j in range(46):
        p=area/f'{j:03d}.json'
        if not p.exists():continue
        import json
        v=json.loads(p.read_text())
        counts.append({k:v[k] for k in ('tile','n','kept','days')})
    pd.DataFrame(counts).to_csv(here/'nm-cones.csv',index=False)
    _,a=sources()
    x=[]
    for label,r,d in unpack(area,46):
        y=a[a.diaSourceId.isin(d.measurement_id)]
        x.append(dict(key=tag(label,r),n=len(d),days=r.days,timespan=np.ptp(d.utc),r=r.r,H=r.H,nearest=r.near,sep=r.gap,
                  prior=len(y),names=' '.join(y.designation.unique())))
    pd.DataFrame(x).to_csv(here/'nm-tracks.csv',index=False)
def verify():
    def read(tag):return pd.read_csv(here/f'nm-{tag}.csv')
    a=read('tracks')
    c=read('cones')
    print('cones',len(c),sum(c.n>0),c.n.sum(),c.kept.sum(),'tracks',len(a),a.n.sum(),a.prior.sum())
    print(a[['key','n','prior','nearest','names']].to_string(index=False))
    old,d,s=map(read,('old','detections','initial'))
    assert d.measurement_id.is_unique and set(s.key)==set(keys)
    for _,z in s.iterrows():
        b=old[old.key==z.key]
        u=d[d.key==z.key]
        summary,q=prior.fit(b,u,z)
        np.testing.assert_allclose(q.joint,u.joint,atol=.001)
        print('prior',summary['prior'],'extra',summary['extra'],'init',summary['initial'],'r',summary['r'])
        if z.key!=keys[0]:continue
        assert not u.prior.any() and not u.mpc.any()
        for mode in ['night','one']:
            p=test(b,u,z,style=mode)
            print('median',p.miss.median(),'worst',p.miss.max(),flush=True)
        # Hold back each of the three 2026 nights in turn. Each training
        # set still contains at least two 2026 nights.
        for t,v in u.groupby(u.utc.astype(int)):
            train=u[u.utc.astype(int)!=t]
            w=pd.concat([b,train.assign(code='X05',mjd=train.utc)],ignore_index=True)
            g=Fit(w.mjd,w.code,w.ra,w.dec,.16,epoch=z.epoch,limits=(b.mjd.min()-2,u.utc.max()+2)).solve(z[cols].values.astype(float))
            rd,cov,_=g.predict(v.utc.to_numpy(),'X05')
            miss=AS*norm(vec(*rd.T)-vec(v.ra,v.dec))
            print('withheld night',t,len(v),max(miss))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    verify()
