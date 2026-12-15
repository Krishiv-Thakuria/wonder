"""Use one measured overnight trail and two more dates to solve depth and radial speed."""
from rubin_overnight import *
from rubin_link import cols
from rubin_drift import assess
from sky import elements
from rubin_link import screen,tdb,observer
from rubin_audit import geometry,predict
from quick import Rapid
from dad_validate import matrices
from sky import dot,C,basis,SYSTEM,norm,unit
from fink_search import coord
import time
from itertools import combinations

def possible(x,d):
    dt=abs(d.utc.values-x.mjd)
    use=(dt>.45)&(dt<152)&(abs(d.V.to_numpy()-x.mag)<1.24)
    use&=AS*norm(vec(d.ra,d.dec)-vec(x.ra,x.dec)) < dt*24*min(8.,190/(x.rmin-5)+.42)+4.
    a=d[use]
    return pd.concat([screen(x,a.iloc[j:j+9500]) for j in range(0,len(a),9500)],ignore_index=True) if len(a) else a

def infer(x,d):
    # Project into the tangent frame of the measured trail. Linear
    # barycentric motion gives (u_i / dt_i - u_j / dt_j) z0 +
    # (u_i - u_j) vz + O_i / dt_i - O_j / dt_j = 0.
    B=basis(vec(x.ra,x.dec))
    o=observer(np.array([x.mjd]),'X05')[0]@B.T
    f=coord(d.assign(mjd=d.utc),(x.ra,x.dec))
    u=f[:,1:3]
    dt=f[:,0]-x.mjd
    a=u/dt[:,None]
    c=(f[:,3:5]-u*f[:,5:6]-AS*o[:2])/dt[:,None]
    days=dt+x.mjd
    t=tdb(x.mjd)
    lo=max(26.,x.rmin-6.)
    hi=min(506.,x.rmax+6.)
    vmax=np.sqrt(2*SYSTEM/lo)
    intervals={k:g.index.values for k,g in d.groupby(days.astype(int))}
    count=0
    coarse=0
    solved=0
    for num,(k,l) in enumerate(combinations(intervals.keys(),2)):
        if num%70==0:print('sweep',num,count,coarse,solved,flush=True)
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        left=intervals[k]
        right=intervals[l]
        for off in range(0,len(left),max(1,65000//len(right))):
            i,j=np.meshgrid(left[off:off+max(1,65000//len(right))],right,indexing='ij')
            i=i.ravel()
            j=j.ravel()
            count+=len(i)
            den=1/abs(dt[i])+1/abs(dt[j])
            A=a[i]-a[j]
            C0=c[i]-c[j]
            W=u[i]-u[j]
            D=np.maximum(dot(A,A),1.e-15)
            z0=-dot(A,C0)/D
            dz=-dot(A,W)/D
            E=C0+A*z0[:,None]
            L=W+A*dz[:,None]
            vr=np.clip(-dot(E,L)/np.maximum(dot(L,L),1.e-12),-vmax,vmax)
            z=z0+dz*vr
            keep=(z0+vmax*abs(dz)>lo-2.)&(z0-vmax*abs(dz)<hi+2.)
            keep&=norm(E+L*vr[:,None])<1.1*den*np.clip(z,lo,hi)+.08
            ids=np.flatnonzero(keep)
            coarse+=len(ids)
            if not len(ids):continue
            vrange=np.column_stack([vr[ids],np.repeat((np.linspace(-1.,1.,11)*vmax)[None],len(ids),axis=0)])
            Z=z0[ids,None]+dz[ids,None]*vrange
            V=c[i[ids],None]+a[i[ids],None]*Z[:,:,None]+u[i[ids],None]*vrange[:,:,None]
            miss=norm(E[ids,None]+L[ids,None]*vrange[:,:,None])
            rho=Z-o[2]
            speed=(V+np.array([x.refx,x.refy])*24)/rho[:,:,None]/24
            dm=norm(speed-np.array([x.vx,x.vy]))
            esc=AS*np.sqrt(2*SYSTEM/np.clip(Z,lo,hi))
            good=(Z>=lo)&(Z<=hi)&(np.hypot(norm(V),AS*vrange)<1.08*esc+.9*Z/abs(dt[i[ids],None]))
            good&=(miss<Z*den[ids,None]*.88+.06)&(dm<4*x.err+.16)
            cost=miss/(Z*den[ids,None])+dm/(4*x.err+.16)+.04*abs(vrange)/vmax
            best=np.where(good,cost,np.inf).argmin(axis=1)
            for r in np.flatnonzero(good.any(axis=1)):
                h=best[r]
                z1=Z[r,h]
                vv=np.r_[V[r,h]/AS,vrange[r,h]]
                st=np.r_[np.r_[o[:2],z1]@B,vv@B]
                solved+=1
                yield i[ids[r]],j[ids[r]],st,t-(z1-o[2])/C
    print('tests',count,'coarse',coarse,'fitted',solved,flush=True)

def apply(t,q,d0,engine):
    start=time.monotonic()
    d=possible(t,d0)
    print('trail',t.track,'source',t.near,round(t.gap,2),'input',len(q),'other',len(d),flush=True)
    if len(d)<2:return [],[]
    z=pd.concat([q,d],ignore_index=True)
    mat,wt=matrices(z.assign(mjd=z.utc,code='X05'))
    n=len(q)
    times,observers,sky,inv=geometry(z)
    ids=z.visit.to_numpy()
    dates=z.utc.values.astype(int)
    ix=list(range(n))+[0,0]
    out=[]
    points=[]
    seen=set()
    for i,j,s,e in infer(t,d):
        ix[-2:]=[i+n,j+n]
        try:
            st,err=engine.fit(s,e,mat[ix],len(ix),wt[ix])
            if not (max(err)<.57 and np.mean(err**2)<.205**2):continue
            el=elements(st)
            if not (el['a']>0 and el['r']>26 and el['q']>5):continue
            # Screen repeated visit times in bulk. A large margin covers
            # the difference between Kepler and N-body predictions over 152 d.
            guess=predict(st[None,:],times-e,observers)[0][0]
            cand=np.flatnonzero(AS*norm(sky-guess[inv])<2.5)
            if len(cand)<len(ix):continue
            dst=norm(engine.evaluate(st,e,mat[cand])[:,:,0])
            m=np.flatnonzero(dst<.66)
            use=cand[m[np.argsort(dst[m])]]
            use=use[np.unique(ids[use],return_index=True)[1]]
            key=tuple(sorted(use))
            if key in seen or len(use)<len(ix):continue
            seen.add(key)
            nights=len(set(dates[use]))
            if nights<3:continue
            y,r=engine.fit(st,e,mat[use],len(use),wt[use])
            obj=elements(y)
            if max(r)>.6 or np.mean(r**2)>.21**2 or obj['a']<=0 or obj['q']<5:continue
        except (ValueError,np.linalg.LinAlgError):continue
        num=len(out)
        obs=z.iloc[use].copy()
        out.append(dict(track=t.track,case=num,n=len(use),nights=nights,span=np.ptp(obs.utc),rms=np.mean(r*r)**.5,
              worst=max(r),V=obs.V.median(),H=obs.V.median()-10*np.log10(obj['r']),epoch=e,**obj,**dict(zip(cols,y))))
        points.append(obs.assign(case=num,residual=r))
    print('accepted',len(out),'seconds',round(time.monotonic()-start,2),flush=True)
    return out,points

def run(selection,tag):
    w=area/tag
    w.mkdir(exist_ok=True,parents=True)
    a=pd.read_csv('measurements/cosmos-trail-motions.csv')
    points=pd.read_csv('measurements/cosmos-trail-inputs.csv')
    from rubin_recover import initial
    frames=[initial(True),query_epoch(1,61089.,61141.)]+[pd.read_csv(f) for f in sorted(area.glob('patch-*.csv.gz'))]
    d=pd.concat(frames,ignore_index=True).drop_duplicates('measurement_id')
    del frames
    y=select(d[(abs(d.templateflux.fillna(0))<1.3*d.psfflux)])
    print('received',len(d),'selected',len(y),flush=True)
    del d
    fn=Rapid(8.,tag)
    if not selection:selection=a[(a.n>=3)&(a.gap>6)].sort_values('signif',ascending=False).track.tolist()
    for j in selection:
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        if (w/f'{j}-done').exists():continue
        t=next(a[a.track==j].itertuples())
        out,groups=apply(t,points[points.oid==j],y,fn)
        if out:
            b=pd.DataFrame(out).sort_values(['nights','n','rms'],ascending=[False,False,True])
            print(b[['track','case','n','nights','span','rms','r','q','H']].head(3).round(3).to_string(index=False),flush=True)
            b.to_csv(w/f'{j}-fits.csv',index=False)
            pd.concat(groups,ignore_index=True).to_csv(w/f'{j}-used.csv.gz',index=False)
        (w/f'{j}-done').write_text(str(len(out)))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tracks',type=int,nargs='*')
    p.add_argument('--tag',default='kernel1')
    a=p.parse_args()
    run(a.tracks,a.tag)
