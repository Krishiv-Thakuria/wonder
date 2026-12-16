"""Match the stellar background of a prediction using only a later same-filter template."""
from decam_maycal import *
from scipy.ndimage import maximum_filter
def conditioned(s,r,rd,t,flux):
    # Use the larger region around the input positions to obtain controls.
    # The brightness cut depends only on the later reference.
    h=r.weight.shape[0]//2
    level=maximum_filter(np.nan_to_num(t,nan=-np.inf),size=2*h+5)
    level=level-np.nanmedian(t)
    xy=pixels(s,unproject(shifts(),rd))
    sky=map_coordinates(level,xy.T[::-1],order=1,mode='constant',cval=np.nan)
    # Match bright stars to within a factor of two, grouping very faint
    # backgrounds within six robust reference noise scales.
    base=mad(t[np.isfinite(t)])
    brightness=np.maximum(6*base,sky)
    a=sample(r,xy)
    ok=(brightness>=brightness[0]*.5)&(brightness<=brightness[0]*2)&np.isfinite(a)
    if not ok[0] or ok.sum()<40:return
    v=a[ok]
    delta=injected(s,r,xy[ok],flux)
    c=np.quantile(v[1:],.99)
    return dict(N=len(v)-1,ge=sum(v[1:]>=v[0]),score=v[0],threshold=c,added=delta[0],median=np.median(v[1:]),
       blank=sum(v[1:]>c),recovered=sum(v[1:]+delta[1:]>c),fraction=np.mean(v[1:]+delta[1:]>c),brightness=sky[0])
def same(num,ref,folder=directory):
    stars=pd.read_csv(folder/'standards.csv')
    t=pd.read_csv(folder/'plan.csv').set_index('expnum').loc[num]
    q=forecast().set_index('expnum').loc[num]
    coords=np.array([[q[k+'ra'],q[k+'dec']] for k in labels])
    rows=[]
    for s in chips(num,folder):
        loc=pixels(s,coords)
        tmpl=warp(s,list(chips(ref,folder)))
        r=response(s,tmpl,t.fwhm/.263/2.355,loc)
        if r is None:continue
        zp,b=standards(s,r,stars)
        for label,rd in zip(labels,coords):
            for mag in [22.,22.5,23.]:
                u=conditioned(s,r,rd,tmpl,10**((zp-mag)/2.5))
                if u is not None:rows.append(dict(num=num,ref=ref,chip=s.name,label=label,mag=mag,**u))
    d=pd.DataFrame(rows)
    print(d.round(3).to_string(index=False),flush=True)
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--num',type=int,default=204186)
    p.add_argument('--ref',type=int,default=853840)
    args=p.parse_args()
    same(args.num,args.ref)
