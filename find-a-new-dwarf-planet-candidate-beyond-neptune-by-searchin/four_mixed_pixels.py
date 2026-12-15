"""Independent warp and CCD tests of four high-ranking mixed-field trials."""
from four_warps import *
from four_chip import prepare as freeze_chip,replay
from four_collect import load,saved
keys=['031-6938','031-1','031-8056']
def capture(deep=False):
    frames=[]
    for name in keys:
        k='15850-'+name
        w,d,r=inputs(k)
        u=w/('warp-'+k)
        with np.load(u/'scores.npz') as f:
            np.savez_compressed(saved/f'deep-{name}-warp.npz',z=f['z'],planted=f['planted'],pick=f['pick'])
        frames.append(pd.read_csv(u/'measured.csv').assign(ref=name))
    pd.concat(frames).to_csv(saved/'deep-ps1.csv',index=False)
    w,d,r=inputs('15850-018-2302')
    freeze_chip(491003,w/r.ref)
    if deep:
        w=folder(15850)/'031'
        p=pd.read_csv(w/'common.csv')
        a=p[p.expnum==379331].copy()
        for i,r in a.iterrows():
            u=w/r.ref
            pix=u/'pixel-379331.csv'
            if pix.exists():
                x=pd.read_csv(pix).iloc[0]
                a.loc[i,'ccd']=x.chip
            else:assert (u/'379331.miss').exists()
        a.to_csv(saved/'deep-379331.csv',index=False)
def run(deep=False):
    s,a,b=load('deepmix')
    m=pd.read_csv(saved/'deep-ps1.csv')
    print('distinct images',m.sha256.nunique(),'rows',len(m))
    def model(name):
        r=a[a.ref==name].iloc[0]
        d=b[b.ref==name].sort_values('mjd')
        g=Fit(d.mjd,site,d.ra,d.dec,.21,epoch=r.epoch,limits=(54500.,62000.)).solve(r[cols].to_numpy(float))
        assert abs(g.rms-r.rms)<.001
        return d,g
    for key in keys:
        d,g=model(key)
        u=m[m.ref==key]
        rd=g.predict(u.utc.values,'F51')[0]
        assert max(AS*norm(vec(*rd.T)-vec(u.ra,u.dec)))<.2
        print(key,'faintest V proxy',d.V.max(),'valid dates',u.utc.astype(int).nunique())
        with np.load(saved/f'deep-{key}-warp.npz') as f:
            np.testing.assert_allclose(f['z'][:,0,0],u.nominal,rtol=2e-6)
            stack.report(key,u,f['z'],f['planted'],f['pick'])
    replay(491003,model('018-2302'))
    if deep:
        t=pd.read_csv(saved/'deep-379331.csv')
        assert set(t.ref)==set(a.ref[(a.p>.05)&(a.group==31)])
        for r in t.itertuples():
            d,g=model(r.ref)
            rd=g.predict([r.mid],site)[0]
            assert AS*norm(vec(*rd[0])-vec(r.ra0,r.dec0))<.004
            print('test',r.ref,'chip',r.ccd,'days from input',r.gap)
            if pd.notna(r.ccd):replay(379331,(d,g),'-'+r.ref)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--deep',action='store_true')
    arg=p.parse_args()
    if arg.freeze:capture(arg.deep)
    run(arg.deep)
