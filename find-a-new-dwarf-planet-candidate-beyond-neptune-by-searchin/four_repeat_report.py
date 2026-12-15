"""Independent stellar histories for the last two initial mixed-field trials."""
from four_repeat_stars import *
from four_collect import load
from pathlib import Path
dest=Path('measurements')
def replay(freeze=False):
    s,a,b=load('mixed')
    for key in targets[1::2]:
        ref=key.split('-',1)[1]
        raw=dest/f'repeat-{ref}-ps1.csv'
        path=dest/f'repeat-{ref}-visits.csv'
        data=dest/f'repeat-{ref}-scores.npz'
        if freeze:
            w,d,r=inputs(key)
            src=w/('warp-'+key)
            pd.read_csv(w/f'ps1-{key}.csv').to_csv(raw,index=False)
            pd.read_csv(src/'measured.csv').to_csv(path,index=False)
            with np.load(src/'scores.npz') as f:
                np.savez_compressed(data,z=f['z'],planted=f['planted'],pick=f['pick'])
        r=a[a.ref==ref].iloc[0]
        d=b[b.ref==ref].sort_values('mjd')
        g=Fit(d.mjd,site,d.ra,d.dec,.21,epoch=r.epoch,limits=(54500.,62000.)).solve(r[cols].to_numpy(float))
        t=pd.read_csv(raw).merge(d[['id','ra','dec','mjd','expnum','V']],on='id',suffixes=['','_input'],validate='many_to_one')
        sep=AS*norm(vec(t.ra,t.dec)-vec(t.ra_input,t.dec_input))
        assert max(abs(sep-t.sep))<.001
        h=t[(sep<.35)&(t.psfQfPerfect>.83)&(t.psfFlux>0)].copy()
        h['mag']=8.90-2.5*np.log10(h.psfFlux)
        rd=g.predict(h.obsTime.values,'F51')[0]
        h['pred']=AS*norm(vec(*rd.T)-vec(h.ra,h.dec))
        for name,v in h.groupby('id'):
            assert v.objID.nunique()==1 and v.imageID.is_unique
            print('orbit',ref,'r',round(r.r,3),'hold',r.hold,'input',name,v.expnum.iloc[0],'rmag',v.V.iloc[0]-.3,'object',v.objID.iloc[0])
            print('visits',len(v),'nights',v.obsTime.astype(int).nunique(),'duration',np.ptp(v.obsTime),'closest in time',min(abs(v.obsTime-v.mjd)))
            print('r-band',v.mag[v.filterID==2].to_list(),'largest miss',max(v.sep),'nearest orbit',min(v.pred))
        m=pd.read_csv(path)
        q=g.predict(m.utc.values,'F51')[0]
        assert max(AS*norm(vec(*q.T)-vec(m.ra,m.dec)))<.2
        with np.load(data) as f:
            np.testing.assert_allclose(f['z'][:,0,0],m.nominal,rtol=2e-6)
            stack.report(key,m,f['z'],f['planted'],f['pick'])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    replay(p.parse_args().freeze)
