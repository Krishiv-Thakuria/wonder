"""Check a four-night July arc on additional exposures, including assigned sources."""
from rubin_brighter import area,request,SimpleNamespace,Time,fetch
from xmm_candidates import unpack,tag,force,Gravity,candidates,rows,basis,AS,vec
import time,argparse,numpy as np
from sky import norm
def initial(label):
    for name,r,d in unpack(area,90):
        if tag(name,r)==label:return d,r
    raise ValueError(label)
def examine(label):
    d,r=initial(label)
    g=force(d,r)
    g.g=Gravity(60900.,61600.)
    x=SimpleNamespace(mjd=round(float(np.median(d.utc))),ra=round(float(d.ra.mean()),3),dec=round(float(d.dec.mean()),3))
    q=request(x,.82)
    b=fetch(q)
    print('raw',label,len(b),flush=True)
    if len(b)>129999:raise ValueError('capacity')
    a=b[(~b.isnegative)&(~b.isdipole)&b.ra.notna()&b.dec.notna()].copy().drop_duplicates('measurement_id')
    a['utc']=Time(a.mjd.values,format='mjd',scale='tai').utc.mjd
    t,ix=np.unique(a.utc.to_numpy(),return_inverse=True)
    rd,c,_=g.predict(t,'X05')
    h=vec(*rd.T)
    delta=AS*np.einsum('nij,nj->ni',basis(h)[:,:2][ix],vec(a.ra,a.dec)-h[ix])
    a['miss']=norm(delta)
    a['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])[ix]
    a['V']=31.4-2.5*np.log10(a.psfflux)+a.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    a['seed']=a.measurement_id.isin(d.measurement_id)
    a['norm']=np.sqrt(np.einsum('ni,nij,nj->n',delta,np.linalg.inv(c+np.eye(2)*.2**2)[ix],delta))
    a=a[(a.norm<7.)|(a.miss<2.)].sort_values('utc')
    a.to_csv(area/f'{label}-more.csv',index=False)
    print(a[['utc','V','band','measurement_id','ssobjectid','seed','miss','sigma','norm']].head(28).round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='+')
    p.add_argument('--archive',action='store_true')
    arg=p.parse_args()
    for label in arg.keys:
        if arg.archive:
            d,r=initial(label)
            g=force(d,r)
            g.g=Gravity(49295.,61415.)
            z=candidates(g,rows())
            if len(z):
                print('archive',len(z),z.name.value_counts().head(4).to_dict(),flush=True)
                z.to_csv(area/f'{label}-prior.csv',index=False)
                # Use rubin_intact.py for complete observer-night testing.
        else:
            examine(label)
            time.sleep(49)
