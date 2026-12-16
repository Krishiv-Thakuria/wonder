"""Compare fixed-position forced flux against common nearby sky offsets."""
from decam_pairpixels import *
from canfind_profile import predict,AS,vec,tdb,norm,observer,statecols
import warnings
def extract(p,r):
    path=p/(r.name+'.tgz')
    grid=np.mgrid[-24:25:3,-24:25:3].reshape(2,-1).T
    grid=grid[np.linalg.norm(grid,axis=1)>=12]
    grid=np.vstack([[0,0],grid])
    pos=[r.ra,r.dec]
    out=[]
    for fr in legacy.frames(path):
        t=legacy.score(fr,pos)
        if t is None or abs(t['mjd']-r.mjd)<2.:continue
        # Map tangent-plane offsets into this detector's native pixels.
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',legacy.FITSFixedWarning)
            w=legacy.WCS(fr[1],naxis=2)
        uv=np.array(pos)+grid*.262/3600./np.array([np.cos(np.deg2rad(r.dec)),1.])
        du=w.all_world2pix(uv,0,quiet=True)
        dx=np.rint(du-du[0]).astype(int)
        z=legacy.score(fr,pos,controls=dx)
        if z is None:continue
        assert abs(z[0]-t['sn'])<1.e-6
        out.append(dict(name=r.name,exp=t['exp'],mjd=t['mjd'],dt=t['mjd']-r.mjd,band=t['band'],
            **{f'pixel{j}':v for j,v in enumerate(z)}))
    return pd.DataFrame(out).drop_duplicates('exp')

def summarize(b):
    z=b.copy()
    cols=[k for k in z if k.startswith('pixel')]
    a=z.groupby((z.mjd-.6).astype(int))[cols].median().dropna(axis=1)
    score=a.median().to_numpy()
    print(z.name.iloc[0],len(z),'images',len(a),'nights','median',round(score[0],3),'exceed',sum(score[1:]>=score[0]),'of',len(score)-1,
          'nights above 2',sum(a.pixel0>2),'of',len(a),flush=True)
    print(a.pixel0.round(3).to_dict())
    return score
def separation(b,s,rd):
    t=b.mjd.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    return AS*norm(u-vec(*rd)).min(axis=0)
def main():
    w=work/'1053'
    p=w/'pair-anchors'
    x=anchors(w,all_visits())
    for r in x.itertuples():
        if not (p/(r.name+'.tgz')).exists():continue
        a=extract(p,r)
        a.to_csv(p/(r.name+'-sky.csv.gz'),index=False)
        summarize(a)
        for j in [0,1,2,3,4]:
            h=w/f'pair-{j}'
            if r.name not in set(pd.read_csv(h/'motion.csv').objectid):continue
            s=pd.read_csv(h/'family.csv')
            g=separation(a,s,[r.ra,r.dec])
            print('pair',j,'minimum predicted separation',g.min(),'where S/N>3',g[a.pixel0>3].min(initial=np.inf))
if __name__=='__main__':main()
