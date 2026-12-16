"""Kepler-view predictions for trial 486. Distance is unconstrained by angular velocity alone."""
from k2_lead import *

def local_model():
    a=read_maps('AB')
    params=refine(a)
    d=read_maps('A')
    k=16
    tm=d['t'][k]
    w=wcs(fits.Header.fromstring(str(d['header'][k])))
    z=hypotheses()
    curve=spline()
    def line(dt):
        t=tm+np.array(dt)
        sky=positions(z,curve,t)[0]
        xy=w.all_world2pix(np.stack(lonlat(sky),axis=1),0,quiet=True)
        xy+=params[:2]+(t-tm)[:,None]*params[2:]/2.9
        return vec(*w.all_pix2world(xy,0).T)
    left,u,right=line([-.01,0.,.01])
    rate=(right-left)/.02
    return tm,u,rate,params
def family(tm,u,rate,rs,vs):
    # Set position at emission time and equate the apparent angular velocity
    # at the reference visit including the varying travel time.
    c=spline()
    obs=c(tm);vo=c(tm,1)
    x,y=np.meshgrid(rs,vs)
    rho=x.ravel()
    pos=obs+u*rho[:,None]
    radial=y.ravel()*np.sqrt(SYSTEM/norm(pos))
    dr=(radial-dot(vo,u))/(1.+radial/C)
    vel=(vo+rho[:,None]*rate+dr[:,None]*u)/(1.-dr[:,None]/C)
    bound=norm(vel)**2*norm(pos)<2.*SYSTEM
    z=pd.DataFrame(np.c_[pos,vel],columns=cols)
    z['epoch']=tm-rho/C
    z['rho']=rho
    z['r']=norm(pos)
    z['radial']=radial
    return z[bound].reset_index(drop=True)
def directions(a,z):
    t=a['t']
    u=positions(z,spline(),t)
    pts=[]
    for i,header in enumerate(a['header']):
        w=wcs(fits.Header.fromstring(str(header)))
        sky=np.stack(lonlat(u[:,i]),axis=1)
        pts.append(w.all_world2pix(sky,0,quiet=True)-a['origin'][i])
    return np.stack(pts)
def calculate(save=False):
    tm,u,rate,params=local_model()
    print('reference',tm,'RA, Dec',lonlat(u),'east,north per hour',basis(u)[:2]@rate*AS/24)
    print('pixel parameters',params)
    z=family(tm,u,rate,np.arange(12.,112.1,.25),np.linspace(-1.4,1.4,29))
    print('states',len(z),'r',z.r.min(),z.r.max(),flush=True)
    a=read_maps('AB')
    m=directions(a,z)
    z['score'],z['valid']=fixed(a,m)[:2]
    z['q']=[elements(x)['q'] for x in z[cols].to_numpy()]
    z['inc']=[elements(x)['inc'] for x in z[cols].to_numpy()]
    print(z.nlargest(3,'score')[['r','rho','score','q','inc']].round(4))
    anchors=z[z.radial==0].copy().reset_index(drop=True)
    indices=np.unique(np.rint(np.linspace(0,len(anchors)-1,9)).astype(int))
    chosen=anchors.iloc[indices].copy().reset_index(drop=True)
    print(chosen[['rho','r','q','inc','valid','score']].round(3).to_string(index=False))
    t=np.arange(57557.,57572.,.02)
    v=positions(chosen,spline(),t)
    ra,dec=lonlat(v)
    rows=[pd.DataFrame(dict(model=k,rho=r.rho,tdb=t,ra=ra[k],dec=dec[k])) for k,r in chosen.iterrows()]
    pred=pd.concat(rows,ignore_index=True)
    print('range across templates arcsec',np.round(AS*norm(v[0]-v[-1])[::100],3))
    if save:
        z.to_csv(lead/'family.csv.gz',index=False)
        chosen.to_csv(lead/'paths.csv',index=False)
        pred.to_csv(lead/'forecast.csv.gz',index=False)
    return z,chosen,pred
if __name__=='__main__':calculate('--save' in sys.argv)
