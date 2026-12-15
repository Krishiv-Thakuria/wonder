"""Assess the Galactic-plane trials with astrometry of persistent field stars."""
from four_decam_plane import *
from sky import basis
from pathlib import Path
saved=Path('measurements')
def freeze(keys):
    items=[]
    for k in keys:
        w,d,r=inputs(k)
        v=query(k)
        t=w/('warp-'+k)
        m=pd.read_csv(t/'measured.csv')
        with np.load(t/'scores.npz') as f:
            np.savez_compressed(saved/f'{k}-warp.npz',z=f['z'],planted=f['planted'],pick=f['pick'])
        items.append((d,v,pd.DataFrame([r]),m))
    for i,part in enumerate(['input','stars','orbit','ps1']):
        a=pd.concat([entry[i].assign(track=key) for entry,key in zip(items,keys)],ignore_index=True)
        a.to_csv(saved/f'plane4-{part}.csv',index=False)
def report():
    def get0(part):return pd.read_csv(saved/f'plane4-{part}.csv')
    inp,near,orb,ims=map(get0,['input','stars','orbit','ps1'])
    for _,r in orb.iterrows():
        k=r.track
        d=inp[inp.track==k].sort_values('mjd')
        y=near[near.track==k].merge(d[['id','ra','dec']],on='id',suffixes=['','_input'],validate='many_to_one')
        y['sep']=AS*norm(vec(y.ra,y.dec)-vec(y.ra_input,y.dec_input))
        assert max(abs(y.sep-y.gap))<.001
        p=y[(y.epochrange>90)&(y.ndet>=3)].sort_values('sep').drop_duplicates('id')
        g=Fit(d.mjd,site,d.ra,d.dec,.21,epoch=r.epoch,limits=(54500.,62000.)).solve(r[cols].to_numpy(float))
        assert abs(g.rms-r.rms)<.001
        print('path',k,'r',round(r.r,2),'H',round(r.H,2),'rms',round(g.rms,4),'hold',round(r.hold,2),'repeat within .20',sum(p.sep<.20),'of',len(d))
        print(p[['id','obj_id','sep','ndet','ndet_ok','epochrange','posstdev']].round(4).to_string(index=False))
        # One common angular offset for every member, 1–6 arcsec from the path.
        rng=np.random.default_rng(54162)
        theta=rng.uniform(0.,2*np.pi,1024)
        shift=np.stack([np.sin(theta),np.cos(theta)],axis=1)*np.sqrt(rng.uniform(1.,36.,1024))[:,None]
        occ=np.zeros(len(shift),int)
        for u in d.itertuples():
            h=y[(y.id==u.id)&(y.epochrange>90)&(y.ndet>=3)]
            if not len(h):continue
            v=vec(u.ra,u.dec)
            xy=AS*(vec(h.ra,h.dec)-v)@basis(v)[:2].T
            occ+=np.min(norm(xy[:,None,:]-shift[None,:,:]),axis=0)<.2
        print('shifted repeats',sum(occ),'of',len(occ)*len(d),'max same shift',max(occ))
        x=ims[ims.track==k]
        pos,c,_=g.predict(x.utc.to_numpy(),'F51')
        print('max PS1 header-midpoint offset',max(AS*norm(vec(*pos.T)-vec(x.ra,x.dec))))
        with np.load(saved/f'{k}-warp.npz',allow_pickle=False) as f:
            z,added,pick=f['z'],f['planted'],f['pick']
            np.testing.assert_allclose(z[:,0,0],x.nominal,rtol=2e-6)
        stack.report(k,x,z,added,pick)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',nargs='+')
    a=p.parse_args()
    if a.freeze:freeze(a.freeze)
    report()
