"""Search for matching distant-object velocities at two epochs as much as fourteen years apart."""
from rubin_decadrift import *
from decam_transfer import catalog
from sky import dot,SYSTEM,C,unit,drift,lonlat
from season_fifth import negative
from canfind_profile import statecols
class Bundle:
    def __init__(self,d,code):
        self.d=d.reset_index(drop=True)
        t=d.mjd.to_numpy()
        self.t=tdb(t)
        self.u=vec(d.ra,d.dec)
        self.w=basis(self.u)[:,:2]
        self.o=observer(t,code,True)
        self.v=(observer(t+.002,code,True)-observer(t-.002,code,True))/.004
        self.rate=d[['vx','vy']].to_numpy()*24/AS
        self.err=np.hypot(d.err,.025).to_numpy()*24/AS
        self.V=d.V.to_numpy()

def match(a,b,i,j):
    # Solve for two ranges. The observed angular rates together with
    # f,g coefficients give four equations linear in those ranges.
    def proj(x,v):return np.einsum('nij,nj->ni',x,v)
    dt=b.t[j]-a.t[i]
    p=a.w[i]
    q=b.w[j]
    u=proj(p,b.u[j])
    w=proj(q,a.u[i])
    e1,e2=a.err[i,None],b.err[j,None]
    g=dt[:,None]
    f=h=np.ones_like(g)
    s1=s2=np.full_like(g,55.)
    for _ in range(4):
        rhs1=proj(p,(b.o[j]-f*a.o[i])/g-a.v[i])
        rhs2=proj(q,(h*b.o[j]-a.o[i])/g-b.v[j])
        k1=1/(e1*s1)
        k2=1/(e2*s2)
        # Weak radial velocity regularization stabilizes low-significance rates.
        prior=1/(.00135*dt+1.4)**2
        A=a.rate[i]*k1
        B=-u/g*k1
        D=w/g*k2
        E=b.rate[j]*k2
        aa=dot(A,A)+dot(D,D)+prior
        ab=dot(A,B)+dot(D,E)-prior
        bb=dot(B,B)+dot(E,E)+prior
        y=dot(A,rhs1*k1)+dot(D,rhs2*k2)
        z=dot(B,rhs1*k1)+dot(E,rhs2*k2)
        det=np.maximum(aa*bb-ab*ab,1.e-25)
        s1=((bb*y-ab*z)/det)[:,None].clip(22.,420.)
        s2=((aa*z-ab*y)/det)[:,None].clip(22.,420.)
        r1=norm(a.o[i]+s1*a.u[i])[:,None]
        r2=norm(b.o[j]+s2*b.u[j])[:,None]
        T=dt[:,None]-(s2-s1)/C
        n2=SYSTEM*T*T/((r1+r2)/2)**3
        f=1.-n2/2*(1.+.5*(r2-r1)/r1)+n2*n2/24
        h=1.-n2/2*(1.-.5*(r2-r1)/r2)+n2*n2/24
        g=T*(1.-n2/6+n2*n2/120)
    pre=a.o[i]+s1*a.u[i]
    post=b.o[j]+s2*b.u[j]
    v=(post-f*pre)/g
    end=(h*post-pre)/g
    H1=a.V[i]-5*np.log10((r1*s1).ravel())
    H2=b.V[j]-5*np.log10((r2*s2).ravel())
    loss1=norm((proj(p,v-a.v[i])/s1-a.rate[i])/e1)
    loss2=norm((proj(q,end-b.v[j])/s2-b.rate[j])/e2)
    ratio=dot(v,v)*r1.ravel()/(2*SYSTEM)
    keep=(np.minimum(r1,r2).ravel()>27.)&(ratio<1.045)&(loss1**2+loss2**2<13.)&(abs(H1-H2)<1.2)
    keep&=(H1+H2<13.6)
    if not keep.any():return
    k=np.flatnonzero(keep)
    y=pd.DataFrame(dict(decam=i[k],rubin=j[k],H1=H1[k],H2=H2[k],rate1=loss1[k],rate2=loss2[k],
                        ratio=ratio[k],epoch=a.t[i[k]]-s1[k,0]/C,r1=r1[k,0],r2=r2[k,0]))
    y[statecols]=np.c_[pre[k],v[k]]
    return y

def run(label,dsig,rsig,rv=.4,ndet=3,other=2,snr=5.3):
    p=out/label
    p.mkdir(exist_ok=True)
    a=catalog()
    b=pd.read_csv(out/'clusters.csv.gz')
    a=a[(a.sig>dsig)&(a.ndet>=ndet)].copy()
    b=b[(b.sig>rsig)&(b.speederr<2.)&(b.rel>=rv)&(b.span>.19)&(b.other<=other)&(b.sn>=snr)].copy()
    print(label,'motion groups',len(a),len(b),flush=True)
    if not len(b):return
    a.to_csv(p/'decam.csv.gz',index=False)
    b.to_csv(p/'rubin.csv.gz',index=False)
    aa=Bundle(a,'W84')
    bb=Bundle(b,'X05')
    tree=cKDTree(bb.u)
    results=[]
    ix=[];jx=[]
    count=0
    for i,v in enumerate(aa.u):
        if stop():return
        j=np.asarray(tree.query_ball_point(v,.60),dtype=int)
        j=j[abs(aa.V[i]-bb.V[j])<1.60]
        if len(j):
            ix.extend([i]*len(j))
            jx.extend(j)
        if len(ix)>25000 or i==len(a)-1:
            if not ix:continue
            count+=len(ix)
            y=match(aa,bb,np.array(ix),np.array(jx))
            if y is not None:results.append(y)
            ix.clear()
            jx.clear()
            if len(results)>1 and sum(map(len,results))>145000:raise ValueError('tighten selection')
    print('coarse',count,'accepted',sum(map(len,results)),flush=True)
    if results:
        z=pd.concat(results,ignore_index=True)
        z.to_csv(p/'matches.csv.gz',index=False)
        print(z[['H1','H2','rate1','rate2','ratio','r1']].describe().round(2).to_string())
if __name__=='__main__':run('first',4.,5.)
