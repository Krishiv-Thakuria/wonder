"""Constrain short-season links using the angular velocity of an entire DECam trail."""
from decam_nearby import *
from season_fifth import refine,negative
from sky import C
place=folder/'season'
def pool(x,ex,point):
    v=vec(x.ra,x.dec)
    use=[]
    for tag,p,r in point:
        if AS*norm(vec(*r[:2])-v)>3600*(1.7+r[2]):continue
        d=collect([(tag,p,r)],ex)
        keep=(abs(d.mjd-x.mjd)<124)&(abs(d.mjd-x.mjd)>.49)&(abs(d.V-x.V)<1.17)
        if keep.any():use.append(d[keep])
    if not use:return
    d=pd.concat(use,ignore_index=True).drop_duplicates('id').sort_values(['mjd','id'])
    return d[AS*norm(vec(d.ra,d.dec)-v)<1.71*3600].reset_index(drop=True)
def projection(x,d):
    v=vec(x.ra,x.dec)
    u=vec(d.ra,d.dec)@basis(v).T
    h=24*(d.mjd.to_numpy()-x.mjd)
    times,ix=np.unique(np.r_[x.mjd,d.mjd],return_inverse=True)
    b=observer(times,'W84')[ix]@basis(v).T
    sky=u[:,:2]/u[:,2,None]
    # Required transverse velocity divided by line-of-sight distance, in
    # arcsec/hour. It's affine in inverse depth and fractional radial rate.
    a=sky*AS/h[:,None]
    c=(b[1:,:2]-b[0,:2]-sky*b[1:,2,None])*AS/h[:,None]
    w=sky*AS/24
    return a,c,w,b[0],h
def narrow(x,d):
    a,c,w,o,h=projection(x,d)
    err=np.full(len(h),np.inf)
    r=np.zeros(len(h))
    v=np.array([x.vx,x.vy])
    vr=np.array([x.refx,x.refy])
    # At each trial depth allow for any bound radial speed.
    sigma=np.maximum(.155,x.rms)/x.lever
    for z in np.geomspace(max(28,x.rmin*.90),min(750,x.rmax*1.16),108):
        vel=a+c/z
        lim=np.sqrt(2*SYSTEM/z)/z
        q=norm(vel-(v*(1-o[2]/z)-vr/z))-norm(w)*lim
        q[norm(vel)>lim*(AS/24+norm(w))+.035]=np.inf
        r[q<err]=z
        err=np.minimum(err,q)
    z=d.assign(delta=err,best=r)
    return z[err<sigma*2.8+.023+.5/abs(h)].reset_index(drop=True)
def first(which):
    m,b=load()
    speed=pd.read_csv(folder/'motion.csv')
    ex=all_visits()
    point=list(pointings())
    place.mkdir(exist_ok=True)
    order=which or speed[(speed.margin<2.75)&(speed.loH<6.1)&(speed.prior>20)].sort_values('S',ascending=False).id.to_list()
    for j in order:
        if (ROOT/'halt').exists() or (place/'stop').exists():return
        file=place/f'{j}.csv.gz'
        if file.exists():continue
        x=speed.loc[j]
        q=pool(x,ex,point)
        if q is None or not len(q):
            print('empty',j,flush=True)
            continue
        a=narrow(x,q)
        print(j,x.field,len(q),len(a),a.mjd.astype(int).nunique(),a.mjd.nunique(),flush=True)
        a.to_csv(file,index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',type=int,nargs='*')
    first(p.parse_args().ids)
