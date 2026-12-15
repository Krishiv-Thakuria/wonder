"""Link Subaru to independent observatories using three years and measured velocities."""
from parallax3 import *
from tracks import load
from sky import stations,C
from pixels import project
import parallax3
from collections import Counter
import json
folder=work/'sites'
def combined():
    folder.mkdir(exist_ok=True,parents=True)
    a,idx=load()
    # Add independent observatories. Subaru comes from an extended
    # snapshot with a weaker standalone rate filter.
    b,w=get()
    d=a[(a.code!='T09')&(a.code!='705')&(a.code.isin([s.decode() for s in stations()]))&
        a.mag.between(14,28.5)&(a.mjd>49400)&(a.rms<.5)].copy().reset_index(drop=True)
    old=rows()
    start=d.start.to_numpy()
    d['band']=old['band'][idx[start]].astype(str)
    d['V']=d.mag+d.band.map(colors).fillna(.2)
    d['S']=d.speed*d.lever/np.maximum(.19,d.rms)
    d['uid']=np.arange(len(d))+len(b)
    d['night']=d.mjd.astype(int)
    n=d.n.to_numpy()
    orig=np.r_[0,np.cumsum(n)[:-1]]
    raw=old[idx[np.arange(sum(n))+np.repeat(start-orig,n)]]
    d['start']=len(w)+orig
    cols=['uid','name','code','night','mjd','band','mag','V','start','n','lever','rms','S','vx','vy','speed','ra','dec']
    x=pd.concat([b[cols],d[cols]],ignore_index=True)
    assert np.array_equal(x.uid,x.index)
    return x,np.r_[w,raw]
def prepare(p):
    a=p.copy()
    t=a.mjd.to_numpy()
    st=a.code.to_numpy()
    a[['ox','oy','oz']]=observer(t,st)
    a[['ux','uy','uz']]=(observer(t+.001,st)-observer(t-.001,st))/.002
    a['tt']=tdb(t)
    a['id']=a.uid.astype(str)
    return a
def mixedcoords(d,center,station=None):
    B=basis(vec(*center))
    u=d[['ox','oy','oz']].values@B.T
    t=d.tt.to_numpy()+u[:,2]/C
    u[:,:2]*=AS
    xy=project(d[['ra','dec']].values,center)
    return np.c_[t,xy,u,d.V]
def mixedrates(x,center,site,sigma):
    B=basis(vec(*center))
    v=vec(x.ra,x.dec)
    p=v@B.T
    vel=np.einsum('ni,nij->nj',x[['vx','vy']].values,basis(v)[:,:2,:])@B.T
    slope=(vel[:,:2]-p[:,:2]*vel[:,2:]/p[:,2:])/p[:,2:]
    o=x[['ux','uy','uz']].values@B.T
    o[:,:2]*=AS
    noise=np.where(x.code.isin(['W84','568','X05','T09','F51','F52','T14']),.175,.27)
    return np.ascontiguousarray(np.c_[slope,o,x.lever,np.maximum(noise,x.rms)],dtype='f8')
def seeds(x,d,center):
    if not len(x):return x
    v=vec(d.ra,d.dec)
    t=d.tt.to_numpy()
    o=d[['ox','oy','oz']].to_numpy()
    a=x.copy()
    ii=x[keys3].to_numpy(int)
    init,epoch=initial(a,ii,center,v,o,t)
    states,rms=refine(init,t[ii]-epoch[:,None],o[ii],v[ii])
    keep=(rms<.42)&(norm(states[:,:3])>30)
    b=a[keep].copy()
    b['rms']=rms[keep]
    b['epoch']=epoch[keep]
    b[cols]=states[keep]
    b['radius']=norm(states[keep,:3])
    b['H']=np.median(d.V.values[ii[keep]],axis=1)-10*np.log10(b.radius)
    b['ids']=[' '.join(row) for row in d.id.to_numpy()[ii[keep]]]
    b['codes']=[' '.join(row) for row in d.code.to_numpy()[ii[keep]]]
    return b
def run():
    a,_=combined()
    p=prepare(a[(a.V.between(14.,28.))&(a.speed<=7.9)&(a.S>.55)].sort_values('mjd').reset_index(drop=True))
    print('sample',len(p),p.code.value_counts().head(10).to_dict(),flush=True)
    fn=library(folder)
    parallax3.coords=mixedcoords
    parallax3.rates=mixedrates
    logs=[]
    output=[]
    for center,x,owned in boxes(p):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        if np.ptp(x.mjd)<370:continue
        if np.any(np.diff(x.mjd)<.0003):
            order=np.argsort(mixedcoords(x,center)[:,0])
            x=x.iloc[order].reset_index(drop=True)
        h,n=search(fn,x,x.uid.isin(owned),center,'mixed',folder,low=32.,high=950.,span=5750.,Hlim=6.75,loss=36.)
        z=seeds(h,x,center)
        logs.append(dict(ra=center[0],dec=center[1],rows=len(x),refined=len(z),**dict(zip(['end','bound','third','window','orbit','motion'],n))))
        if len(z):output.append(z.assign(ra=center[0],dec=center[1]))
        if len(logs)%60==0:print('cells',len(logs),'orbit sets',sum(map(len,output)),flush=True)
    q=pd.DataFrame(logs)
    q.to_csv(folder/'fields.csv',index=False)
    print(len(q),q.sum().to_dict(),flush=True)
    if output:
        y=pd.concat(output,ignore_index=True)
        y.to_csv(folder/'seeds.csv.gz',index=False)
        print(y.codes.value_counts().head(10))
        print(y.nsmallest(6,'loss')[['ids','codes','radius','H','loss']].round(4))
if __name__=='__main__':run()
