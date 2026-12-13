"""Fit links of two independent multi-night ITF arcs, including crowded fields."""
import json,time
import numpy as np,pandas as pd
from sky import DATA,rows,norm,unit,vec,observer,tdb,AS,dot,stations,SYSTEM,C,elements,basis
from orbit import Fit
from known import Catalog

def profile(obs):
    t=tdb(obs['mjd'])
    u=vec(obs['ra'],obs['dec'])
    o=observer(obs['mjd'],obs['code'])
    delta=t-t.mean()
    slope=delta/(delta@delta)
    return t.mean(),unit(u.mean(0)),o.mean(0),slope@u,slope@o,np.sqrt(slope@slope)

def plausible(i,j,b,d):
    t,x,o,v,w,err=b
    dt=t[j]-t[i]
    if not 105<dt<11000:return
    if abs(d.V[i]-d.V[j])>2.5:return
    lo=max(27.,max(d.low[i],d.low[j])-2-.0047*dt)
    hi=min(400.,min(d.high[i],d.high[j])+2+.0047*dt)
    if hi<=lo or norm(x[j]-x[i])>(.005*dt+norm(o[j]-o[i])+.15)/lo:return
    # Approximate distances and transverse velocity at each arc. Use a broad
    # tolerance for finite-arc curvature, topocentre and long time baselines.
    r=np.geomspace(lo,hi,100)[:,None]
    rd=np.linspace(-1,1,17)[None]*np.sqrt(2*SYSTEM/r)
    ra=r-rd*dt*.5
    rb=r+rd*dt*.5
    def position(R,k):
        a=dot(o[k],x[k])
        return o[k]+(np.sqrt(np.maximum(1.,R*R-dot(o[k],o[k])+a*a))-a)[...,None]*x[k]
    p=position(ra,i)
    q=position(rb,j)
    chord=(q-p)/dt
    ok=(dot(chord,chord)<2.8*SYSTEM/r)&(ra>25)&(rb>25)
    if not ok.any():return
    loss=0.
    for k,y,sign in [(i,p,1),(j,q,-1)]:
        pred=chord+sign*.5*SYSTEM*y*dt/norm(y)[...,None]**3
        angular=(pred-w[k])/norm(y-o[k])[...,None]
        gap=norm(np.cross(x[k],angular-v[k]))*AS
        tol=.4*err[k]+.14+.00008*dt
        loss=loss+(gap/tol)**2
    m=np.unravel_index(np.argmin(np.where(ok,loss,np.inf)),loss.shape)
    if loss[m]>36:return
    return float(r[m[0],0]),float(loss[m])

def run():
    d=pd.read_csv(DATA/'anchors.csv',dtype={'code':str,'name':str})
    obs=rows()
    groups=[obs[i] for i in json.load(open(DATA/'anchor_ids.json'))]
    b=[np.asarray(x) for x in zip(*(profile(a) for a in groups))]
    pairs=[]
    for i in range(len(d)):
        for j in np.flatnonzero(b[0]>b[0][i]+105):
            out=plausible(i,j,b,d)
            if out is not None:pairs.append((i,j,*out))
        if i%50==0: print('filter',i,len(pairs),flush=True)
    print('to fit',len(pairs),flush=True)
    catalog=Catalog()
    keep=[]
    for num,(i,j,rr,loss) in enumerate(sorted(pairs,key=lambda r:r[3])):
        a=np.concatenate([groups[i],groups[j]])
        f=Fit(a['mjd'],a['code'],a['ra'],a['dec'],.18)
        try:
            f.solve(f.initial(rr))
        except (ValueError,RuntimeError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        if f.rms<=.45 and el['a']>0 and el['r']>=28:
            near=catalog.near(a[0]['mjd'],a[0]['code'],a[0]['ra'],a[0]['dec'],1)
            print(num,d.name[i],d.name[j],round(f.rms,4),round(el['r'],3),round(el['inc'],3),near,flush=True)
            keep.append(dict(i=i,j=j,id1=d.name[i],id2=d.name[j],n=len(a),span=np.ptp(a['mjd']),
                 epoch=f.epoch,rms=f.rms,worst=norm(f.res).max(),near=near[0][0],sep=near[0][1],
                 **el,**dict(zip(['x','y','z','vx','vy','vz'],f.state))))
        if num%100==0:print('fit',num,len(keep),flush=True)
    pd.DataFrame(keep).to_csv(DATA/'pairs.csv',index=False)
if __name__=='__main__':run()
