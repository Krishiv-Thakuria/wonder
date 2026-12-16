"""Look between Rubin visits for isolated positives on a bound bright orbit."""
from rubin_singlechain import *
from collections import defaultdict

def prepare():
    a=pd.read_csv(home/'positive.csv.gz')
    a=a[~(a.ra.between(144,155)|a.ra.between(185,190))].copy()
    return a.sort_values('mjd').reset_index(drop=True)

def geometry(a):
    t,k=np.unique(a.mjd.to_numpy(),return_inverse=True)
    return tdb(t)[k],vec(a.ra,a.dec),observer(t,'X05')[k],a.V.to_numpy()

def interval(i,j,geom):
    # Reference axis is the first observed direction. For a trial barycentric
    # depth, compare the chord speed transverse to this axis with escape speed.
    t,u,o,mag=geom
    dt=t[j]-t[i]
    w=u[i]
    rmin=np.maximum(30.,10.**((np.minimum(mag[i],mag[j])-6.03)/10.)-1.)
    dr=o[j]-o[i]
    dc=dot(w,u[j])
    dp=dot(dr,w)
    b=dr-dp[:,None]*w
    d=u[j]/dc[:,None]-w
    h=dot(d,d).clip(1.e-18)
    z=-dot(d,b)/h
    # Cushion includes endpoint errors, the unknown radial speed and curvature.
    tol=.0255/np.sqrt(rmin)*dt+.00019
    margin=tol**2-dot(b+z[:,None]*d,b+z[:,None]*d)
    width=np.sqrt(margin.clip(0.)/h)
    mid=z+dot(o[j],w)
    lo=np.maximum(rmin,mid-width-.25)
    hi=np.minimum(360.,mid+width+.25)
    take=(margin>0.)&(hi>lo)&(abs(mag[i]-mag[j])<1.13)
    return i[take],j[take],lo[take],hi[take]

def project(i,j,tm,om,r,geom):
    t,u,o,_=geom
    k=(tm-t[i])/(t[j]-t[i])
    x=o[i]+u[i]*(r-dot(u[i],o[i]))[:,None]
    y=o[j]+u[j]*((r-dot(u[i],o[j]))/dot(u[i],u[j]))[:,None]
    v=x+k[:,None]*(y-x)-om
    return unit(v),norm(v)

def inspect(i,j,lo,hi,middle,geom):
    t,u,o,mag=geom
    rows=[]
    for tr,ii,mid in middle:
        if stop():return
        # First allow for time spread of the query group.
        a,_=project(i,j,t[mid],o[mid],lo,geom)
        b,_=project(i,j,t[mid],o[mid],hi,geom)
        span=t[j]-t[i]
        bound=np.maximum(0.,(t[mid]-t[i])*(t[j]-t[mid]))*.029
        pad=2.+bound+np.max(abs(t[ii]-t[mid]))*175.
        radius=(.5*norm(b-a)+pad/AS)
        found=tr.query_ball_point(.5*(a+b),radius)
        count=np.fromiter(map(len,found),int,len(i))
        if count.sum()==0:continue
        k=np.repeat(np.arange(len(i)),count)
        m=ii[np.concatenate([z for z in found if len(z)])]
        good=abs(mag[m]-.5*(mag[i[k]]+mag[j[k]]))<1.04
        m=m[good];k=k[good]
        e=i[k];f=j[k]
        aa,da=project(e,f,t[m],o[m],lo[k],geom)
        bb,db=project(e,f,t[m],o[m],hi[k],geom)
        v=bb-aa
        l=(dot(v,u[m]-aa)/dot(v,v).clip(1.e-22)).clip(0.,1.)
        r=lo[k]+(hi[k]-lo[k])*l*da/((1.-l)*db+l*da)
        err=AS*norm(u[m]-aa-v*l[:,None])
        keep=err<.79+bound[k]
        if keep.any():
            rows.append(np.c_[e[keep],m[keep],f[keep],lo[k][keep],hi[k][keep],r[keep],err[keep]])
    if rows:return np.concatenate(rows)

def scan(a,first=0,last=99999):
    geom=geometry(a)
    t,u,o,mag=geom
    nights=a.night.to_numpy()
    trees={};groups=defaultdict(list)
    for night in np.unique(nights):
        ids=np.flatnonzero(nights==night)
        trees[night]=ids,cKDTree(u[ids])
        for h in np.split(ids,np.flatnonzero(np.diff(t[ids])>.036)+1):
            groups[night].append((cKDTree(u[h]),h,h[len(h)//2]))
    root=home/'between';root.mkdir(exist_ok=True)
    for day,(ids,tree) in trees.items():
        if day<first or day>last:continue
        file=root/f'{day}.npz'
        if file.exists():continue
        count=np.zeros(4,dtype=np.int64)
        records=[]
        for end,(jj,other) in trees.items():
            if end-day<3 or end-day>58:continue
            middle=[g for k,h in groups.items() if day<k<end for g in h]
            if not middle:continue
            # Separation cannot exceed reflex motion plus bound transverse speed.
            radius=(end-day+.6)*.000797
            for start in range(0,len(ids),480):
                if stop():return
                ix=ids[start:start+480]
                v=other.query_ball_point(u[ix],radius)
                n=np.fromiter(map(len,v),int,len(ix))
                count[0]+=n.sum()
                if not n.any():continue
                i=np.repeat(ix,n)
                j=jj[np.concatenate([z for z in v if len(z)])]
                i,j,lo,hi=interval(i,j,geom)
                count[1]+=len(i)
                if not len(i):continue
                count[2]+=len(i)*len(middle)
                for z in range(0,len(i),2400):
                    s=slice(z,z+2400)
                    h=inspect(i[s],j[s],lo[s],hi[s],middle,geom)
                    if h is None:continue
                    count[3]+=len(h)
                    records.append(h)
                    if count[3]>350000:raise ValueError('large ambiguity')
        if stop():return
        result=np.concatenate(records) if records else np.empty((0,7))
        np.savez_compressed(file,z=result,counts=count)
        if count[0]:print(day,count,time.ctime(),flush=True)
if __name__=='__main__':scan(prepare(),*map(int,sys.argv[1:]))
