"""Test the brightest nominal stellar encounter with independent orbit subsets."""
from prediction import observations,fit
from sky import DATA,AS,AU,tdb,vec,earth,basis,norm,unit
from astropy.time import Time
import numpy as np,pandas as pd

def direct(f,a,guess):
    # Use a dense grid of actual orbit predictions then a local line fit.
    # This does not use the interpolator, search grid or optimizer of appulses.
    ref=Time(float(a.ref_epoch),format='jyear',scale='tt').mjd
    n=vec(float(a.ra),float(a.dec))
    vel=(a.pmra*basis(n)[0]+a.pmdec*basis(n)[1])/(AS*1000.)
    def eval_at(t):
        body,cov,r=f.predict(t,'500')
        T=tdb(t)
        target=unit(n+(T-ref)[:,None]/365.25*vel-earth(T)*a.parallax/(AS*1000))
        offsets=((vec(*body.T)-target)@basis(n)[:2].T)*AS
        return offsets,cov,r
    t=guess+np.arange(-360,361)/1440.
    d,_,_=eval_at(t)
    k=norm(d).argmin()
    if k==0 or k==len(t)-1:raise ValueError('outside search window')
    vel2=(d[k+1]-d[k-1])/120
    delay=-d[k]@vel2/(vel2@vel2)
    epoch=t[k]+delay/86400
    q,cov,r=eval_at(epoch+np.array([-1.,0.,1.])/86400)
    along=unit(q[2]-q[0])
    cross=np.array([-along[1],along[0]])
    projected=q[1]@cross
    scale=r[1]*AU/AS
    return dict(utc=Time(epoch,format='mjd',precision=0).isot,delay=(epoch-guess)*86400.,
        cross=projected,km=projected*scale,sigma=np.sqrt(cross@cov[1]@cross),
        speed=norm(q[2]-q[0])*.5*scale,radius=6378.137/scale)

def run():
    near=pd.read_csv(DATA/'appulses.csv',dtype={'source':str})
    best=near[near.margin<0].nsmallest(1,'G').iloc[0]
    stars=pd.read_csv(DATA/f'gaia-track-{best.year}.csv',dtype={'source_id':str})
    a=stars[stars.source_id==best.source].iloc[0]
    guess=Time(best.utc).mjd
    print('star',a.source_id,a.phot_g_mean_mag,'guess',best.utc,flush=True)
    d=observations()
    variants=[('all',d,.08),('diagonal',d,0.),('larger shared',d,.15),
              ('exclude DECam',d[d.code!='W84'],.08),
              ('original seasons',d[~d.year.isin([2019,2023])],.08)]
    variants.extend(('omit '+str(y),d[d.year!=y],.08) for y in sorted(d.year.unique()) if y!=2019)
    rows=[]
    for name,sel,sigma in variants:
        f=fit(sel,sigma)
        result=direct(f,a,guess)
        if name=='all':
            assert abs(result['cross']-best.cross)<.0002 and abs(result['delay'])<1.
        rows.append(dict(variant=name,n=len(sel),**result))
    table=pd.DataFrame(rows)
    table.to_csv(DATA/'priority_star.csv',index=False)
    print(table.round(5).to_string(index=False))

if __name__=='__main__':run()
