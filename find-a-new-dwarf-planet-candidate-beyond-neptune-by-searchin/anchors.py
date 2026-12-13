"""Find short arcs and profile sky-plane velocity vs range and range rate."""
import numpy as np
import pandas as pd
from sky import AS, C, SYSTEM, DATA, rows, stations, norm, unit, dot, vec, basis, observer, tdb, elements, drift

def groups(a):
    j=np.lexsort((a['mjd'],a['name'],a['code']))
    b=a[j]
    # Also break reused names on gaps of more than one opposition.
    i=np.r_[0,1+np.flatnonzero((b['name'][1:]!=b['name'][:-1])|
               (b['code'][1:]!=b['code'][:-1])|(np.diff(b['mjd'])>130))]
    n=np.diff(np.r_[i,len(b)])
    r,s=b[i],b[i+n-1]
    dt=s['mjd']-r['mjd']
    ok=(n>=4)&(dt>.5)&(dt<=150)&(r['mjd']>35000)&(s['mjd']<=70000)
    ok&=norm(vec(r['ra'],r['dec'])-vec(s['ra'],s['dec']))*AS<(dt*160+10)
    for start,count in zip(i[ok],n[ok]):
        if b['code'][start] in stations() and b['name'][start].strip():
            yield j[start:start+count]

# Approximate V offsets for typical red TNOs, used for triage, not sizes.
colors={'g':-.45,'r':.32,'i':.58,'z':.72,'y':.75,'R':.38,'I':.8,'w':.20,'G':.22}
def vmag(obs):
    m=np.array([i['mag']+colors.get(i['band'].decode(),.2) for i in obs])
    return np.nanmedian(m) if np.isfinite(m).any() else np.nan

class Arc:
    def __init__(self,obs):
        self.obs=obs
        self.xyz=vec(obs['ra'],obs['dec'])
        self.b=basis(unit(self.xyz.mean(axis=0)))
        self.t=tdb(obs['mjd'])
        self.epoch=self.t.mean()
        self.o=observer(obs['mjd'],obs['code'])
        self.xy=self.xyz@self.b.T
        self.xy=self.xy[:,:2]/self.xy[:,2:]
        self.local=self.o@self.b.T
        self.sig=np.where(np.isin(obs['code'],[b'X05',b'F51',b'F52',b'W84',b'T14',b'568',b'T09']),.15,.3)

    def profile(self,z,vz):
        """For each z, vz grid point fit four transverse parameters.
        Two fixed-point updates include light time, perspective, and a
        constant central acceleration with jerk over short arcs."""
        z,vz=np.broadcast_arrays(z,vz)
        z,vz=z.ravel()[:,None],vz.ravel()[:,None]
        dt=self.t-self.epoch-(z-self.local[:,2])/C
        acc=-SYSTEM/z**3
        w=1/self.sig**2
        w=w/w.sum()
        for iteration in range(2):
            f=1+.5*acc*dt**2-.5*acc*(vz/z)*dt**3
            g=dt+acc*dt**3/6
            rho=z*f+vz*g-self.local[:,2]
            rhs=self.xy[None]*rho[:,:,None]+self.local[None,:,:2]
            a=np.sum(w*f*f,axis=1,keepdims=True)
            b=np.sum(w*f*g,axis=1,keepdims=True)
            d=np.sum(w*g*g,axis=1,keepdims=True)
            p=np.einsum('ij,ijk->ik',w*f,rhs)
            q=np.einsum('ij,ijk->ik',w*g,rhs)
            x=(d*p-b*q)/(a*d-b*b)
            v=(a*q-b*p)/(a*d-b*b)
            if not iteration:
                dt=self.t-self.epoch-rho*np.sqrt(1+dot(self.xy,self.xy))/C
                acc=-SYSTEM/(z*z+dot(x,x)[:,None])**1.5
        res=(f[:,:,None]*x[:,None]+g[:,:,None]*v[:,None]-rhs)/rho[:,:,None]*AS
        chi2=np.sum(dot(res,res)/self.sig**2,axis=1)
        states=np.column_stack([np.column_stack([x,z])@self.b,np.column_stack([v,vz])@self.b])
        return states,chi2,np.sqrt(dot(res,res).mean(axis=1))

    def grid(self,nr=500,nv=15):
        z=np.geomspace(28,400,nr)
        vz=np.linspace(-1,1,nv)[:,None]*np.sqrt(2*SYSTEM/z)
        st,c,rms=self.profile(z,vz)
        r=norm(st[:,:3])
        circ2=SYSTEM/r
        ok=(dot(st[:,3:],st[:,3:])<2*circ2)
        if not np.any(ok): return None
        k=np.argmin(np.where(ok,c,np.inf))
        # Zoom once to avoid rejecting good arcs between coarse cells.
        z0=st[k,:3]@self.b[2]
        v0=st[k,3:]@self.b[2]
        zz=z0*(1+np.linspace(-4/nr,4/nr,61))
        vv=v0+np.sqrt(2*SYSTEM/z0)*np.linspace(-3/nv,3/nv,31)[:,None]
        fine,c2,rms2=self.profile(zz,vv)
        ok2=dot(fine[:,3:],fine[:,3:])<2*SYSTEM/norm(fine[:,:3])
        k2=np.argmin(np.where(ok2,c2,np.inf))
        if ok2[k2] and c2[k2]<c[k]:
            best,loss,err=fine[k2],c2[k2],rms2[k2]
        else: best,loss,err=st[k],c[k],rms[k]
        # Coarse likelihood support; include at least the refined optimum.
        plausible=r[ok&(c<loss+9)]
        radii=np.r_[norm(best[:3]),plausible]
        return best,loss,err,radii.min(),radii.max()

def search():
    obs=rows()
    hits=[]
    ids=[]
    tested=0
    for i in groups(obs):
        tested+=1
        a=Arc(obs[i])
        out=a.grid()
        if out is None: continue
        st,chi2,rms,lo,hi=out
        if rms>.42: continue
        r=norm(st[:3])
        mag=vmag(a.obs)
        H=mag-5*np.log10(r*norm(st[:3]-a.o.mean(axis=0)))
        rec=dict(id=len(ids),code=a.obs['code'][0].decode(),name=a.obs['name'][0].decode().strip(),
                 n=len(i),nights=1+np.sum(np.diff(a.t)>.5),days=np.ptp(a.t),epoch=a.epoch,
                 ra=a.obs['ra'][0],dec=a.obs['dec'][0],V=mag,H=H,rms=rms,chi2=chi2,
                 low=lo,high=hi,**elements(st),**dict(zip(['x','y','z','vx','vy','vz'],st)))
        hits.append(rec)
        ids.append(i.tolist())
        if len(ids)%100==0: print('tested',tested,'hits',len(ids),flush=True)
    import json
    df=pd.DataFrame(hits)
    df.to_csv(DATA/'anchors.csv',index=False)
    (DATA/'anchor_ids.json').write_text(json.dumps(ids))
    print('total',tested,'hits',len(ids))
    print(df.groupby('code').size().nlargest(15))
    print(df[df.nights>=3].sort_values('H').head(20).iloc[:,:17].round(3).to_string(index=False))

if __name__=='__main__': search()
