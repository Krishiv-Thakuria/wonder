"""Interpolate independent PTF detections across gaps in nightly coverage."""
from ptf_fields import *
from arc_nodes import Arc,C,SYSTEM,dot,unit,limited
from orbit import Fit
from sky import elements
from known import Catalog

def predict(a,i,k,g):
    s=(a.time-a.time[i])/(a.time[k]-a.time[i])
    dx=a.x-a.x[i]-s[:,None]*(a.x[k]-a.x[i])
    dq=a.q-a.q[i]-s[:,None]*(a.q[k]-a.q[i])
    v=a.V
    good=abs(v-(v[i]+v[k])*.5)<1.08
    for rad in (1.25,.9,.85):
        gap=norm(dx+dq*g)
        idx=np.flatnonzero(good&(gap<rad))
        rows=idx[np.argsort(gap[idx])]
        keep=rows[np.unique(a.utc[rows],return_index=True)[1]]
        if len(keep)<4 or np.unique(a.utc[keep].astype(int)).size<4:return
        g=-np.sum(dx[keep]*dq[keep])/max(1.e-6,np.sum(dq[keep]**2))
    if 1./550<=g<=1./27:return tuple(keep),g

def solve(d,g):
    f=Fit(d.mjd,site,d.ra,d.dec,.24,limits=(d.mjd.min()-40,d.mjd.max()+40))
    limited(f,f.initial(1./g))
    e=elements(f.state)
    return f,e

def trial(n,cat):
    d=pd.read_csv(folder/f'f{n:03d}.csv').sort_values('mjd').reset_index(drop=True)
    a=Arc(d,site,list(fields())[n][:2])
    out={}
    for i,j,k,y,lever in a.triples(11,46,lo=28,hi=450,rad=.94):
        for p,q,r,g in zip(i,j,k,y):
            h=predict(a,p,r,g)
            if h is None:continue
            idx,gg=h
            out[idx]=gg
    print('triples',n,a.count,'groups',len(out),flush=True)
    groups=[]
    used=[]
    for idx,g in sorted(out.items(),key=lambda x:-len(x[0])):
        if any(set(idx)<=v for v in used):continue
        x=d.iloc[list(idx)]
        try:f,e=solve(x,g)
        except (ValueError,np.linalg.LinAlgError):continue
        if f.rms>.39 or e['a']<=0 or e['q']<6 or e['r']<27:continue
        used.append(set(idx))
        ref=x.iloc[len(x)//2]
        name,dist=cat.near(ref.mjd,site,ref.ra,ref.dec,1)[0]
        print('arc',n,len(x),x.nid.nunique(),round(f.rms,3),round(e['r'],3),round(e['q'],3),name,dist,flush=True)
        groups.append(x.assign(tile=n,group=len(used),initial=1/g,res=norm(f.res),near=name,sep=dist))
    if groups:pd.concat(groups).to_csv(folder/f'fit{n:03d}.csv',index=False)
    pd.DataFrame([dict(tile=n,n=len(d),close=a.count[0],pairs=a.count[1],trial=a.count[2],selected=a.count[3],groups=len(out),fit=len(used))]).to_csv(folder/f'count{n:03d}.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',nargs='*',type=int)
    a=p.parse_args()
    cat=Catalog()
    for k in a.tiles or range(len(list(fields()))):
        if not (folder/f'f{k:03d}.csv').exists():continue
        trial(k,cat)
