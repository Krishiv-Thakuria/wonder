"""Fit light in the science, template, and difference stamps independently."""
import argparse
from astropy.io import fits
from scipy.optimize import least_squares
from alerts import get_stamp
from pixels import mad
from exchange_id import input_data,np,pd
from survivor_refs import score
from survey_api import nsc,write
from sky import norm,vec,AS


def center(id,kind):
    z=fits.getdata(get_stamp(id,kind)).astype(float)
    y,x=np.indices(z.shape).astype(float)
    x-=(z.shape[1]-1)/2
    y-=(z.shape[0]-1)/2
    r=np.hypot(x,y)
    s=np.isfinite(z)&(r<6.)
    sky=z[r>9]
    z-=np.nanmedian(sky)
    z/=mad(sky)
    def residual(a):
        dx,dy,width,flux,base,u,v=a
        model=flux*np.exp(-((x-dx)**2+(y-dy)**2)/(2*width**2))+base+u*x+v*y
        return (z-model)[s]
    opt=least_squares(residual,[0.,0.,1.8,max(1.,np.nanmax(z[r<2])),0.,0.,0.],
                      bounds=([-3,-3,.7,0,-50,-20,-20],[3,3,4,1e5,50,20,20]),loss='soft_l1')
    a=opt.x
    return dict(id=id,kind=kind,x=a[0],y=a[1],width=a[2],amplitude=a[3],resid=mad(opt.fun))


def run(i,j,remote):
    w,x,f=input_data(i,j)
    rows=[]
    for s in x[x.station=='X05'].id:
        for k in ['Difference','Science','Template']:rows.append(center(s[1:],k))
    a=pd.DataFrame(rows)
    print(a.round(4).to_string(index=False))
    a.to_csv(w/'centers.csv',index=False)
    for tag,g in a.groupby('id'):
        y=g.set_index('kind')[['x','y']]
        print(tag,'pixel separation',norm((y.loc['Template']-y.loc['Difference']).to_numpy()),flush=True)
    if not remote:return
    path=w/'persistent.csv.gz'
    if not path.exists():
        cones=['q3c_radial_query(ra,dec,%.9f,%.9f,0.001)'%(r.ra,r.dec) for r in x.itertuples()]
        sql='select id,ra,dec,ndet,deltamjd,gmag,rmag,imag,zmag from nsc_dr2.object where ndet>=2 and ('+' or '.join(cones)+')'
        raw=nsc(sql)
        if raw.startswith(b'id,ra,'):write(path,raw)
    if path.exists():
        t=pd.read_csv(path)
        for r in x.itertuples():
            z=AS*norm(vec(t.ra,t.dec)-vec(r.ra,r.dec))
            print(r.id,'background',t.assign(sep=z)[z<3.5].round(5).to_string(index=False),flush=True)
    refs=[]
    for r in x.itertuples():
        try:
            z=score('xbg-'+r.id,[r.ra,r.dec])
            print(r.id,z,flush=True)
            refs.append(dict(id=r.id,**z))
            pd.DataFrame(refs).to_csv(w/'references.csv',index=False)
        except Exception as e:print('unavailable',r.id,type(e).__name__,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('trial',type=int)
    p.add_argument('--remote',action='store_true')
    a=p.parse_args()
    run(a.tile,a.trial,a.remote)
