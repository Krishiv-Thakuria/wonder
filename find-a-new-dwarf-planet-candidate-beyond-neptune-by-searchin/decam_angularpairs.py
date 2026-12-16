"""Pair rates within one observing season before searching for separate apparitions."""
from decam_angularrate import *
from canfind_profile import profile
from decam_colortest import timed
def candidates(a,days=52.):
    d=normal(a).sort_values('mjd').reset_index(drop=True)
    tt=d.mjd.to_numpy()
    u=vec(d.ra,d.dec)
    o=observer(tt,'W84',True)
    B=basis(u)[:,:2]
    ref=d[['ra0','dec0']].to_numpy()
    v=d[['vx','vy']].to_numpy()
    m=d.V.to_numpy()
    sig=d.sig.to_numpy()
    err=d.err.to_numpy()
    tree=cKDTree(u)
    out=[]
    for i in np.flatnonzero(sig>2.85):
        j=np.array(tree.query_ball_point(u[i],min(2.1*3600,days*24*6.8)/AS))
        gap=abs(tt[j]-tt[i])
        j=j[(gap>.46)&(gap<days)&(abs(m[i]-m[j])<.95)&((sig[j]<2.85)|(j>i))]
        if not len(j):continue
        dt=24*(tt[j]-tt[i])
        chord=AS*((u[j]-u[i])@B[i].T)
        w=chord/dt[:,None]
        good=(norm(w)<6.8)&(norm(chord)>1.7)
        j=j[good];dt=dt[good];w=w[good]
        if not len(j):continue
        r=np.geomspace(29.,1050.,213)
        s=o[i]@u[i]
        rho=np.sqrt(r*r-o[i]@o[i]+s*s)-s
        avg=-AS*((o[j]-o[i])@B[i].T)/dt[:,None]
        residual=w[:,None,:]-avg[:,None,:]/rho[:,None]
        aerr=norm(residual)-AS*np.sqrt(2*SYSTEM/r)/rho/24.
        valid=aerr<(.56/abs(dt)+.018)[:,None]
        u1=(v[i]-w)[:,None,:]-(ref[i]-avg)[:,None,:]/rho[:,None]
        u2=(v[j]-w)[:,None,:]-(ref[j]-avg)[:,None,:]/rho[:,None]
        loss=(norm(u1)/np.hypot(err[i],.046))**2+(norm(u2)/np.hypot(err[j,None],.046))**2
        ok=valid&(loss<18.)
        H=(m[i]+m[j,None])/2.-5*np.log10(r*rho)
        for b in np.flatnonzero(ok.any(axis=1)):
            k=j[b]
            ii,jj=sorted([i,k])
            inds=np.flatnonzero(ok[b])
            best=inds[loss[b,inds].argmin()]
            out.append(dict(first=d.id.iloc[ii],second=d.id.iloc[jj],gap=abs(dt[b])/24.,n=int(d.ndet.iloc[i]+d.ndet.iloc[k]),
                dV=abs(m[i]-m[k]),V=(m[i]+m[k])/2.,lo=r[inds[0]],hi=r[inds[-1]],r=r[best],hmin=H[b,inds[-1]],hmax=H[b,inds[0]],
                power=np.hypot(sig[i],sig[k]),weak=min(sig[i],sig[k]),loss=loss[b,best]))
    return pd.DataFrame(out)
def run(w):
    a=pd.read_csv(w/'rates.csv.gz')
    q=candidates(a)
    print(w.name,'pairs',len(q),flush=True)
    if not len(q):return
    q=q.sort_values(['weak','loss'],ascending=[False,True]).reset_index(drop=True)
    q.to_csv(w/'pairs.csv',index=False)
    print(q.head(5).round(3).to_string(index=False),flush=True)
    return q
if __name__=='__main__':
    for p in sorted(work.glob('1???/rates.csv.gz')):run(p.parent)
