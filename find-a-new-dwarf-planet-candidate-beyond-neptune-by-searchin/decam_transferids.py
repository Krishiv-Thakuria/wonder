"""Identify short-arc aliases using previously published recovery tests in this directory."""
from decam_transfernext import *
from contextlib import redirect_stdout
from canfind_chain import join
from pathlib import Path
import io,sys
base=Path('measurements')
packet=base/'transfer'

def known_fits():
    for label,step in [('1003',1.),('recover',1.),('seasons',1.),('matches',.40)]:
        root=base/('angular-'+label)
        ex=pd.read_csv(root/'visits.csv')
        for s in sorted(root.glob('*/state.csv')):
            if not (s.parent/'forecast'/'measure.csv.gz').exists():continue
            with redirect_stdout(io.StringIO()):
                f,z,y=join(s.parent,ex,step)
            assert f.rms<.32
            yield pd.read_csv(s).body.iat[0],f,z
    from decam_fp35 import verify
    with redirect_stdout(io.StringIO()):
        f,z=verify()
    yield '2026 FP35',f,z

def tag(x):
    frames=[]
    detail=[]
    for name,f,z in known_fits():
        u,cov,d=f.predict(x.mjd.to_numpy(),'W84')
        err=AS*norm(vec(x.ra,x.dec)-vec(*u.T))
        sigma=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        a=pd.DataFrame(dict(id=x.objectid.to_numpy(),err=err,formal=sigma,used=x.measid.isin(z.measid).to_numpy()))
        b=a.groupby('id').agg(n=('err','size'),maxerr=('err','max'),formal=('formal','max'),used=('used','sum')).reset_index()
        detail.append(b.assign(body=name))
        h=b[b.maxerr<1.5]
        frames.append(h.assign(body=name))
        print(name,len(z),round(f.rms,4),'groups',len(h),'measurements',h.n.sum(),flush=True)
    return pd.concat(frames,ignore_index=True),pd.concat(detail,ignore_index=True).set_index(['body','id'])
def freeze():
    packet.mkdir(exist_ok=True)
    a=pd.read_csv(out/'fits.csv')
    h=pd.read_csv(out/'next.csv')
    ids=set(' '.join(a.ids).split())|set(h[h.pass4&(h.control==0)].id)
    m=raw(ids)
    ex=all_visits()
    u=timed(m[m.exposure.isin(ex.exposure)],ex)
    assert not ids-set(u.objectid)
    keep=['objectid','measid','expnum','ra','dec','mjd','sig','V','flags']
    u[keep].to_csv(packet/'positions.csv.gz',index=False)
    a.to_csv(packet/'fits.csv.gz',index=False)
    h.to_csv(packet/'next.csv.gz',index=False)

def inspect(p=packet):
    x=pd.read_csv(p/'positions.csv.gz')
    a=pd.read_csv(p/'fits.csv.gz')
    h=pd.read_csv(p/'next.csv.gz')
    assert x.measid.is_unique
    z,detail=tag(x)
    assert z.id.is_unique
    k=z.set_index('id').body
    def names(s):return '|'.join(sorted(set(k.loc[i] for i in s.split() if i in k.index)))
    a['names']=a.ids.map(names)
    h['names']=(h.ids+' '+h.id).map(names)
    b=a[(a.p>.001)&(a.e<1)&(a.q>12)&(a.H<6.85)&(a.spread<2.1)]
    print('tagged trials',sum(a.names!=''),'of',len(a),'wider physical set',sum(b.names!=''),'of',len(b))
    print(h.groupby('control').pass4.agg(['sum','size']))
    assert h.pass4.equals((h.rate_error<4)&(h.scaled<5.)&(h.vDiff<1.15))
    assert not h.duplicated(['idx','ids','id','control']).any()
    assert set(h.ids)<=set(b.ids)
    # For each passing prediction, recompute the direction and covariance
    # after withholding all the exposures of the extra group.
    g=Gravity(55000.,62000.)
    rows=[]
    for i,r in h[h.pass4].iterrows():
        seed=a[(a.idx==r.idx)&(a.ids==r.ids)]
        assert len(seed)==1
        t=seed.iloc[0]
        y=x[x.objectid.isin(r.ids.split())]
        assert len(y)==t.n and r.id not in r.ids.split()
        m=pd.concat(examine(t,pd.DataFrame([r]),y,g))
        m=m[m.control==r.control].iloc[0]
        assert m.pass4
        np.testing.assert_allclose([m.scaled,m.sep,m.rate_error],[r.scaled,r.sep,r.rate_error],atol=.0002)
        dx=x[x.objectid==r.id]
        joint=pd.concat([y,dx],ignore_index=True).sort_values('mjd')
        nights=(joint.mjd-.6).astype(int).nunique()
        entry=dict(seed=r.ids,id=r.id,control=r.control,sep=m.sep,scaled=m.scaled,rate=m.rate_error,body=r.names,nights=nights)
        if r.names:
            groups=r.ids.split()+[r.id]
            gaps=detail.loc[[(r.names,i) for i in groups]]
            entry.update(known_groups=sum(gaps.maxerr<1.5),worst=gaps.maxerr.max(),worst_id=gaps.maxerr.idxmax()[1],
                uncertainty=gaps.loc[gaps.maxerr.idxmax(),'formal'])
        if len(dx)==r.ndet and r.control==0:
            f=Fit(joint.mjd,'W84',joint.ra,joint.dec,joint.sig,epoch=t.epoch,limits=(55000.,62000.)).solve(t[statecols].to_numpy(float))
            entry.update(n=len(joint),rms=f.rms,p=chi2.sf(f.chi2,2*len(joint)-6))
        rows.append(entry)
    result=pd.DataFrame(rows)
    print(result.round(4).to_string(index=False))
    assert len(result)==int(h.pass4.sum())
    return a,z,result
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    a,z,r=inspect()
    if '--freeze' in sys.argv:
        z.to_csv(packet/'recovered.csv',index=False)
        r.to_csv(packet/'passes.csv',index=False)
