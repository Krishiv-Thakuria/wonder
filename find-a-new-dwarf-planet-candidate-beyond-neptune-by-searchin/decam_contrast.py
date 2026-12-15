"""Compare fixed DECam predictions with eight equally spaced nearby offsets."""
from decam_batch import *
from pixels import mad
from scipy.ndimage import gaussian_filter,map_coordinates
from shutil import copyfile
angles=np.arange(8)*np.pi/4.
dx=np.r_[0.,22.*np.cos(angles)]
dy=np.r_[0.,22.*np.sin(angles)]
def score(v,r,width):
    im=v.astype(float)
    y,x=np.indices(v.shape)
    dist=np.hypot(y-r.y,x-r.x)
    good=np.isfinite(im)&(im!=0)
    if good.mean()<.96:return
    z=np.where(good,im-np.median(im[good]),0.)
    c=gaussian_filter(z,width)-gaussian_filter(z,4.5*width)
    use=good&(dist<35)&(dist>10)
    scale=mad(c[use])
    if scale<=1.e-7 or not np.isfinite(scale):return
    s=(c-np.median(c[use]))/scale
    rad=np.clip(2.5*r.sigma/.263,1.6,4.6)
    cx,cy=r.x+dx,r.y+dy
    center=map_coordinates(s,[cy,cx],order=1)
    peak=[]
    offset=[]
    for u,t in zip(cx,cy):
        d=np.hypot(y-t,x-u)
        if not good[d<rad+3].all():return
        j,i=np.unravel_index(np.argmax(np.where(d<rad,s,-np.inf)),s.shape)
        peak.append(s[j,i])
        offset.append(d[j,i]*.263)
    return dict(noise=scale,radius=rad*.263,offset=offset[0],
            **{f'center{j}':k for j,k in enumerate(center)},
            **{f'peak{j}':k for j,k in enumerate(peak)})
def checks(where,base=saved):
    z=pd.read_csv(base/'plans.csv')
    t=pd.read_csv(base/'exposure.csv').iloc[0]
    d=pd.read_csv(where/'detectors.csv')
    a=z.merge(d,on='trial',suffixes=('_state',''))
    assert a.selected.all() and a.trial.is_unique
    results=[]
    with np.load(where/'chips.npz') as raw:
        for r in a.itertuples():
            p=score(raw[str(r.trial)],r,t.fwhm/.263/2.355)
            if p is not None:results.append(dict(trial=r.trial,**p))
    q=a.merge(pd.DataFrame(results),on='trial')
    print('paths',len(z),'selected',sum(z.selected),'cutouts',len(a),'good',len(q),'chips',q.chip.nunique(),flush=True)
    for label,u in [('all',q),('p > .01',q[q.p>.01]),('p > .01 and q > 25',q[(q.p>.01)&(q.q>25)])]:
        print(label,len(u),flush=True)
        for k in ['center','peak']:
            w=u[[k+str(j) for j in range(9)]].to_numpy()
            print(k,'above 5',(w>5).sum(axis=0),'above 8',(w>8).sum(axis=0),'median',np.median(w,axis=0).round(2),flush=True)
    sel=['trial','chip','rms','r','q','H','sigma','gap','mag','margin','dV','center0','peak0','offset']
    for view in [q.nsmallest(8,'rms'),q[q.p>.01].nlargest(9,'center0'),q.nlargest(6,'center0')]:
        print(view[sel].round(3).to_string(index=False),flush=True)
    return q
def repeat(all_cases=False):
    v=pd.read_csv(saved/'seeds.csv')
    d=pd.read_csv(saved/'obs.csv',dtype={'code':str,'source':str})
    r=pd.read_csv(saved/'exposure.csv')
    s=pd.read_csv(saved/'plans.csv')
    if not all_cases:
        w=s[(s.selected)&(s.p>.01)]
        v=v[v.trial.isin(w.trial)]
    x=plan(v,d,r)
    assert len(x)==len(v)
    old=s.set_index('trial').loc[x.trial]
    np.testing.assert_allclose(x[['rms','sigma','mag','H']],old[['rms','sigma','mag','H']],atol=.0002)
    assert max(norm(vec(x.ra,x.dec)-vec(old.ra,old.dec))*AS)<.005
    assert np.array_equal(old.selected.to_numpy(),x.selected.to_numpy())
    print('matched predictions',len(x))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    p.add_argument('--plan',action='store_true')
    p.add_argument('--preview',action='store_true')
    a=p.parse_args()
    if a.plan:repeat(a.all)
    elif a.preview:checks(bundle).to_csv(bundle/'scores.csv',index=False)
    else:
        if a.freeze:
            for f in ['detectors.csv','chips.npz']:copyfile(bundle/f,saved/f)
        checks(saved)
        repeat(a.all)
