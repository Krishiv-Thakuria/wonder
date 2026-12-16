"""Assemble disconnected groups of triplets and screen directions for prior orbits."""
from rubin_singlearc import *
from canfind_profile import profile,predict,statecols
from known import Catalog
from sky import elements
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

def groups(a):
    z=np.vstack([np.load(w)['z'] for w in sorted((home/'between').glob('*.npz'))])
    ii=z[:,:3].astype(int)
    keys,ix=np.unique(ii,return_inverse=True)
    p=coo_matrix((np.ones(len(z)*2),(ix[:,:2].ravel(),ix[:,1:].ravel())),shape=(len(keys),len(keys)))
    n,l=connected_components(p,directed=False)
    print('components',n,'points',len(keys),'triples',len(z),flush=True)
    b=a.iloc[keys].assign(label=l)
    b['sig']=np.hypot(b.sig,.063)
    return b,z,l[ix[:,0]]
def model(h,c):
    d=profile(h,nr=530,nv=21,site='X05')
    if not len(d):return
    z=d[d.delta<9.]
    t=h.mjd.to_numpy()
    j=h.iloc[0]
    name,sep=c.near(j.mjd,'X05',j.ra,j.dec,1)[0]
    b=z.iloc[0]
    r=dict(n=len(h),nights=h.night.nunique(),t=t[0],days=np.ptp(t),V=h.V.median(),dV=np.ptp(h.V),
        rms=b.rms,chi=b.chi,r=b.r,H=b.H,Hmin=z.H.min(),Hmax=z.H.max(),rmin=z.r.min(),rmax=z.r.max(),
        prior=name,near=sep,epoch=b.epoch,**b[statecols].to_dict())
    return r,z

def run():
    a=prepare()
    d,z,g=groups(a)
    c=Catalog()
    d.to_csv(home/'groups.csv',index_label='index')
    rows=[]
    for i,h in d.groupby('label'):
        if stop():return
        q=home/str(i);q.mkdir(exist_ok=True)
        h.to_csv(q/'points.csv',index_label='index')
        m=model(h,c)
        if m is None:continue
        r,u=m
        rows.append(dict(label=i,**r))
        if r['chi']<14+4*len(h) and r['rms']<.4 and r['Hmin']<6.38:
            u.to_csv(q/'profile.csv.gz',index=False)
        if i%15==0:print(i,len(h),round(r['chi'],2),flush=True)
    x=pd.DataFrame(rows)
    x.to_csv(home/'summary.csv',index=False)
    y=x[(x.chi<14+4*x.n)&(x.rms<.4)]
    z=y[y.near>8].sort_values(['H','chi'])
    print('all',len(x),'ok',len(y),'near',sum(y.near<=8),'remaining',len(z),'nights>=4',sum(z.nights>=4))
    print(z[z.n>=4].iloc[:20,:17].round(3).to_string(index=False))
if __name__=='__main__':run()
