"""Test physical ranges, compact peaks and withheld images after digital tracking."""
import argparse
import numpy as np,pandas as pd
from sky import AS,observer,vec,basis,norm,SYSTEM,dot,unit
from shift_map import path,STEP,BAD,layout,fields
from shift_search import positions,coords
from field_download import ROOT

def bound_ranges(key,d,t,sign):
    # Distance at the first endpoint is free. Minimize transverse speed by
    # projecting the initial barycentric position onto the final sightline.
    # Include a 0.45" tolerance on endpoint displacement. This is a screen,
    # not an orbit determination or an uncertainty interval.
    obs=observer(t,'T14')*sign
    rot=basis(vec(*fields[key][:2]))
    half=layout(key)
    a,b=d.a.to_numpy(int),d.b.to_numpy(int)
    def direction(x,y):
        q=(d[[x,y]].values-half)*STEP/AS
        return unit(np.column_stack([q,np.ones(len(q))])@rot)
    u=direction('ax','ay')
    v=direction('bx','by')
    delta=obs[a]-obs[b]
    days=t[b]-t[a]
    z=np.geomspace(26.5,405.,400)
    lo=np.full(len(d),np.inf)
    hi=np.zeros(len(d))
    for j in range(0,len(d),1024):
        i=slice(j,j+1024)
        r=delta[i,None]+u[i,None]*z[None,:,None]
        r-=v[i,None]*dot(r,v[i,None])[:,:,None]
        allowed=np.sqrt(2*SYSTEM/z)*days[i,None]+.45*z/AS
        ok=norm(r)<allowed
        lo[i]=np.min(np.where(ok,z,np.inf),axis=1)
        hi[i]=np.max(np.where(ok,z,0.),axis=1)
    return lo,hi

ang=np.arange(8)*np.pi/4
circle=np.column_stack([np.cos(ang),np.sin(ang)])
# Inspect the profile of the source in the moving reference frame.
offsets=np.vstack([np.zeros(2),.24*circle,.60*circle,1.44*circle])
def sample(m,xy):
    half=m.shape[0]//2
    grid=xy/STEP+half
    ij=np.floor(grid).astype(int)
    x,y=ij[...,0],ij[...,1]
    ok=(x>=0)&(x+1<2*half)&(y>=0)&(y+1<2*half)
    x=np.where(ok,x,0)
    y=np.where(ok,y,0)
    dx,dy=(grid-ij).reshape(-1,2).T
    dx,dy=dx.reshape(x.shape),dy.reshape(y.shape)
    a,b,c,d=m[y,x],m[y,x+1],m[y+1,x],m[y+1,x+1]
    ok&=(a!=BAD)&(b!=BAD)&(c!=BAD)&(d!=BAD)
    s=((a*(1-dx)+b*dx)*(1-dy)+(c*(1-dx)+d*dx)*dy)/100
    return np.where(ok,s,np.nan)

def training(maps,xy):
    tab={}
    for night in range(2):
        region=range(3*night,3+3*night)
        stack=np.stack([sample(maps[i],xy[:,i,None,:]+offsets[None]) for i in region],axis=1)
        # Use the same positions in the other visit as a static template.
        ref=np.stack([sample(maps[i],xy[:,list(region)]) for i in range(3-3*night,6-3*night)],axis=1)
        cnt=np.isfinite(ref).sum(axis=1)
        static=np.nansum(ref,axis=1)/np.maximum(cnt,1)
        core=stack[:,:,0]
        usable=(cnt>=2)&np.isfinite(core)
        valid=usable.sum(axis=1)
        z=np.where(usable,core-static,np.nan)
        # An average stellar profile must peak near the track in BOTH visits.
        arr=np.where(usable[:,:,None],stack,0)
        avg=np.nansum(arr,axis=1)/np.maximum(1,valid)[:,None]
        h=avg[:,0]
        inner=avg[:,1:9]
        ring=avg[:,9:17]
        outer=avg[:,17:25]
        cols={'n':valid,'flux':h,'diff':np.nansum(z,axis=1)/np.maximum(1,valid),
              'sky':np.max(np.where(usable,static,-np.inf),axis=1),
              'floor':np.min(np.where(usable,core,np.inf),axis=1),
              'peak':np.max(np.where(usable,core,-np.inf),axis=1),
              'slope':inner.max(axis=1)-h,'wing':ring.max(axis=1)-h,
              'depth':h-np.median(ring,axis=1),'outer':outer.max(axis=1)}
        for name,v in cols.items():tab[name+str(night)]=v
    return pd.DataFrame(tab)

def compact(df):
    ok=np.ones(len(df),bool)
    for i in '01':
        h=df['flux'+i]
        ok&=(df['n'+i]>=2)&(df['diff'+i]>2.25)&(df['sky'+i]<2.6)
        ok&=(df['floor'+i]>.6)&(df['peak'+i]<2.25*h)
        ok&=(df['slope'+i]<.8+.08*h)&(df['wing'+i]<.8)
        ok&=(df['depth'+i]>.21*h)&(df['outer'+i]<4+h)
    ok&=(df.n0+df.n1>=5)&(df.flux0/df.flux1).between(.30,3.33)
    return ok

def withheld(key,d,t,w,sign,maps):
    # Predict checks for 11 choices within the admissible interval. Report
    # best AND median. A selected range is not independent of the checks.
    if not len(d):return pd.DataFrame()
    trial=np.linspace(0.,1.,11)
    sub=d.iloc[np.repeat(np.arange(len(d)),len(trial))].copy()
    sub['rho']=(1/((1-trial)/d.low.values[:,None]+trial/d.high.values[:,None])).ravel()
    pred=positions(sub,t,w,layout(key),sign)[:,6:]
    z=[]
    for i in range(pred.shape[1]):
        x=pred[:,i]
        core=sample(maps[6+i],x)
        ref=np.stack([sample(m,x) for m in maps[:6]],axis=1)
        n=np.isfinite(ref).sum(axis=1)
        sky=np.nansum(ref,axis=1)/np.maximum(n,1)
        sig=np.where((n>=2)&(sky<2.5),core-np.maximum(0,sky),np.nan)
        z.append(sig)
    vals=np.stack(z,axis=1).reshape(len(d),len(trial),-1)
    count=np.isfinite(vals).sum(axis=2)
    sums=np.nansum(vals.clip(-5,8),axis=2)/np.sqrt(np.maximum(1,count))
    best=np.argmax(sums,axis=1)
    ids=np.arange(len(d))
    diag={'check':sums.max(axis=1),'median':np.median(sums,axis=1),
          'usable':count[ids,best],'range':sub.rho.values.reshape(len(d),-1)[ids,best]}
    for j in range(vals.shape[2]):diag[f'test{j}']=vals[ids,best,j]
    return pd.DataFrame(diag)

def run(key,sign=1,maps=None,label=''):
    t,w=coords(key)
    if maps is None:maps=[np.load(path(key,e),mmap_mode='r') for e in fields[key][3]]
    base=ROOT/key/('shift'+label+('' if sign>0 else '-null'))
    d=pd.read_csv(base.with_suffix('.ranked.csv'))
    n=len(d)
    d['low'],d['high']=bound_ranges(key,d,t,sign)
    d=d[d.high>0].reset_index(drop=True)
    d['rho']=np.clip(d.rho,d.low,d.high)
    xy=positions(d,t,w,layout(key),sign)
    df=pd.concat([d,training(maps,xy)],axis=1)
    df['compact']=compact(df)
    df.to_csv(base.with_suffix('.training.csv'),index=False)
    keep=df[df.compact].reset_index(drop=True)
    checks=withheld(key,keep,t,w,sign,maps)
    keep=pd.concat([keep,checks],axis=1)
    if len(keep):keep=keep.sort_values('check',ascending=False)
    keep.to_csv(base.with_suffix('.test.csv'),index=False)
    print(key,sign,'distinct',n,'compatible',len(df),'compact',len(keep),flush=True)
    if len(keep):
        cols=['ra','dec','total','low','high','flux0','flux1']+list(checks.columns)
        print(keep[cols].head(10).round(4).to_string(index=False),flush=True)
    return keep

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',choices=list(fields))
    for key in p.parse_args().fields:
        for sign in [1,-1]:run(key,sign)
