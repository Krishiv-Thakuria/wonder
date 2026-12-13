"""Extend complete multi-night MPC arcs with a lone observing night.

For each possible association fit directly to its rows in Cartesian ICRF.
At fixed Lagrange coefficients the two projected coordinates on each
measurement are linear in all six components. Use repeated least squares,
with a weak radial-speed prior to tame poorly constrained geometries.
This is only an initial filter. Final validation must use full dynamics.
"""
import numpy as np,pandas as pd,json,time
from sky import DATA,AS,C,SYSTEM,stations,rows,observer,tdb,vec,basis,dot,norm,unit,elements,drift
from tracks import load
from triples import fg
from anchors import vmag

keys=['x','y','z','vx','vy','vz']

def solve(anchor,others,epoch,lo,hi,ids):
    inds=np.concatenate([np.broadcast_to(anchor[None,:],(len(others),len(anchor))),others],axis=1)
    a=rows()[inds]
    t=tdb(a['mjd'].ravel()).reshape(a.shape)
    o=observer(a['mjd'].ravel(),a['code'].ravel(),True).reshape(*a.shape,3)
    u=vec(a['ra'],a['dec'])
    P=basis(u)[...,:2,:]
    sig=np.where(np.isin(a['code'],[b'X05',b'F52',b'W84',b'F51',b'T09',b'568']),.16,.28)
    D=np.einsum('bnij,bnj->bni',P,o)
    axis=u[:,0]
    span=np.ptp(t,axis=1)
    # The prior corresponds to 0.0015 au/d at an illustrative range of 48 au.
    reg=np.zeros((len(ids),6))
    reg[:,3:]=axis*(48./AS/.0015)
    dt=t-epoch-48/C
    f,g=np.ones_like(t),dt
    for iteration in range(9):
        # Include observatory position in the right-hand side, projecting
        # each measurement onto its two independent tangent vectors.
        A=np.concatenate([P*f[:,:,None,None],P*g[:,:,None,None]],axis=-1)/sig[:,:,None,None]
        A=A.reshape(len(ids),-1,6)
        AT=A.transpose(0,2,1)
        G=AT@A+reg[:,:,None]*reg[:,None,:]
        b=AT@(D/sig[:,:,None]).reshape(len(ids),-1,1)
        try: state=np.linalg.solve(G,b)[:,:,0]
        except np.linalg.LinAlgError: state=(np.linalg.pinv(G,rcond=1e-17)@b)[:,:,0]
        r,v=state[:,:3],state[:,3:]
        R=norm(r)
        esc=dot(v,v)*R/(2*SYSTEM)
        # First-iterate secant velocities differ from the osculating velocity.
        ok=(R>max(24,lo-3))&(R<hi+4)&(esc<.99999)&np.isfinite(R)
        if not ok.any(): return
        if not ok.all():
            a,t,o,u,P,sig,D,reg,dt,ids,span,f,g,r,v,R,state=[x[ok] for x in [a,t,o,u,P,sig,D,reg,dt,ids,span,f,g,r,v,R,state]]
        xyz=r[:,None,:]*f[:,:,None]+v[:,None,:]*g[:,:,None]
        dt=t-epoch-norm(xyz-o)/C
        f,g,_,_=fg(dt,r[:,None,:],v[:,None,:])
        if iteration in [1,4,8]:
            delta=f[:,:,None]*r[:,None,:]+g[:,:,None]*v[:,None,:]-o
            err=norm(unit(delta)-u)*AS
            rms=np.sqrt(np.mean(err**2,axis=1))
            if iteration==8:
                good=(rms<.55)&(err.max(axis=1)<2.)
                for j in np.flatnonzero(good):
                    el=elements(state[j])
                    H=vmag(a[j])-5*np.log10(R[j]*np.median(norm(delta[j])))
                    yield dict(track=ids[j],epoch=epoch,rms=rms[j],worst=err[j].max(),n=a.shape[1],
                               span=span[j],H=H,**el,**dict(zip(keys,state[j])))
            else:
                ok=rms<(np.where(span>3000,250.,20.) if iteration==1 else np.where(span>3000,25.,3.))
                if not ok.any():return
                a,t,o,u,P,sig,D,reg,dt,ids,span,f,g=[x[ok] for x in [a,t,o,u,P,sig,D,reg,dt,ids,span,f,g]]

def scan():
    d=pd.read_csv(DATA/'anchors.csv',dtype={'code':str,'name':str})
    anchors=[np.array(x) for x in json.load(open(DATA/'anchor_ids.json'))]
    t,ix=load()
    u=vec(t.ra.values,t.dec.values)
    frames=rows()
    support=t.code.isin([s.decode() for s in stations()]).values&(t.rms.values<.55)
    hits=[]
    count=0
    start=time.monotonic()
    for j,arc in enumerate(d.itertuples()):
        dt=abs(t.mjd.values-arc.epoch)
        floor=np.maximum(26.,np.maximum(t.rmin.values,arc.low)-dt*.0047-1.5)
        limit=(2.27+dt*np.sqrt(2*SYSTEM/floor)*1.15)/floor
        ok=support&(dt>np.maximum(120.,arc.days+50))&(dt<9000.)
        ok&=norm(u-vec(arc.ra,arc.dec))<np.minimum(limit,1.01)
        ok&=(t.rmax.values>=arc.low-2.-dt*.0047)&(t.rmin.values<=arc.high+2.+dt*.0047)
        ok&=(t.mag.values==0)|(abs(t.mag.values-arc.V)<2.25)|np.isnan(arc.V)
        count+=ok.sum()
        for n,group in t[ok].groupby('n'):
            for k in range(0,len(group),1000):
                part=group.iloc[k:k+1000]
                other=ix[part.start.values[:,None]+np.arange(n)]
                for result in solve(anchors[j],other,arc.epoch,arc.low,arc.high,part.index.values):
                    hits.append(dict(anchor=j,first=arc.name,second=t.name[result['track']],**result))
        if j%20==0:
            print(j,count,len(hits),round(time.monotonic()-start,1),flush=True)
            if hits:pd.DataFrame(hits).to_csv(DATA/'bridge.partial.csv',index=False)
    print('examined',count,'hits',len(hits))
    df=pd.DataFrame(hits)
    df.to_csv(DATA/'bridge.csv',index=False)
    print(df.nsmallest(20,'H').iloc[:,:16].round(4).to_string(index=False))
if __name__=='__main__':scan()
