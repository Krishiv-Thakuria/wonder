"""Future stellar approaches, for planning new astrometry of RL00js0.

A geocentric proximity screen only. A nominal path crossing the projected Earth
is insufficient to predict that a particular site will see an occultation.
"""
from sky import DATA,AS,AU,vec,basis,unit,norm,earth,tdb,lonlat,dot,planet
from ps1 import model
from astropy.time import Time
from scipy.spatial import cKDTree
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
import numpy as np,pandas as pd,requests,time

def field(y,rd):
    dest=DATA/f'gaia-track-{y}.csv'
    if not dest.exists():
        lo=rd.min(axis=0)-.025
        hi=rd.max(axis=0)+.025
        q=f"""SELECT TOP 100000 source_id,ref_epoch,ra,dec,pmra,pmdec,parallax,
              ra_error,dec_error,pmra_error,pmdec_error,parallax_error,phot_g_mean_mag,ruwe
              FROM gaiadr3.gaia_source WHERE ra BETWEEN {lo[0]:.7f} AND {hi[0]:.7f}
              AND dec BETWEEN {lo[1]:.7f} AND {hi[1]:.7f} AND ruwe<1.4
              AND phot_g_mean_mag<19.5 AND pmra IS NOT NULL AND pmdec IS NOT NULL"""
        url='https://gea.esac.esa.int/tap-server/tap/sync'
        r=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=140)
        r.raise_for_status()
        if not r.text.startswith('source_id'):raise ValueError(r.text[:100])
        dest.write_bytes(r.content)
        time.sleep(4)
    g=pd.read_csv(dest,dtype={'source_id':str})
    if len(g)>=100000:raise ValueError('possible truncation')
    return g

def process(f,y):
    start,end=Time([f'{y}-03-01',f'{y}-10-01']).mjd
    t=np.arange(start,end+.125,.125)
    rd,_,_=f.predict(t,'500')
    g=field(y,rd)
    print('year',y,'stars',len(g),flush=True)
    p=vec(g.ra.values,g.dec.values)
    pm=np.einsum('ij,ijk->ik',g[['pmra','pmdec']].values,basis(p)[:,:2])/(1000*AS)
    px=g.parallax.values/(1000*AS)
    ref=(g.ref_epoch.values-2000.)*365.25+51544.5
    center=(start+end)/2
    pred=unit(p+pm*((center-ref)/365.25)[:,None])
    u=vec(*rd.T)
    body=CubicSpline(t,u)
    obs=CubicSpline(t,earth(tdb(t)))
    trees=cKDTree(u)
    # Include up to a half year of proper motion, parallax and a full
    # sample step. Refine every distinct local minimum along the path.
    pad=15.+AS*(.5*norm(pm)+1.1*abs(px))
    neighbors=trees.query_ball_point(pred,pad/AS)
    points=[]
    for i,near in enumerate(neighbors):
        if not len(near):continue
        def star(x):
            return unit(p[i]+np.asarray((x-ref[i])/365.25)[...,None]*pm[i]-px[i]*obs(x))
        def distance(x):
            return norm(star(x)-unit(body(x)))*AS
        idx=np.sort(near)
        ds=distance(t[idx])
        ok=(ds<=np.r_[np.inf,ds[:-1]])&(ds<=np.r_[ds[1:],np.inf])&(ds<2.+pad[i])
        for k in idx[ok]:
            if k==0 or k==len(t)-1:continue
            result=minimize_scalar(lambda dt:distance(t[k]+dt),bounds=(-.125,.125),
                                   method='bounded',options={'xatol':1e-9})
            if result.fun>1.5:continue
            epoch=t[k]+result.x
            h=1./1440.
            velocity=((body(epoch+h)-star(epoch+h))-(body(epoch-h)-star(epoch-h)))/(2*h)
            points.append((epoch,i,star(epoch),velocity,result.fun))
    if not points:return []
    epochs=np.array([p[0] for p in points])
    co,cov,r=f.predict(epochs,'500')
    result=[]
    for j,(epoch,i,star,v,sep) in enumerate(points):
        b=vec(*co[j])
        axes=basis(b)[:2]
        rate=axes@v*AS
        tangent=unit(rate)
        cross=np.array([-tangent[1],tangent[0]])
        err=axes@(b-star)*AS
        if abs(norm(err)-sep)>.0002:raise ValueError('interpolation mismatch')
        dt=(epoch-ref[i])/365.25
        a=g.iloc[i]
        # Approximate stellar variance ignoring Gaia's parameter correlations.
        extra=np.array([a.ra_error**2+(dt*a.pmra_error)**2,a.dec_error**2+(dt*a.pmdec_error)**2])
        var=cov[j]+np.diag((extra+a.parallax_error**2)*1.e-6)
        sigma=np.sqrt(cross@var@cross)
        timing=np.sqrt(tangent@var@tangent)/norm(rate)*86400
        sun=unit(planet(tdb(epoch),10)-obs(epoch))
        elong=np.rad2deg(np.arccos(dot(b,sun)))
        earth_radius=6378.137*AS/(r[j]*AU)
        event_radius=(6378.137+200.)*AS/(r[j]*AU)
        result.append(dict(year=y,utc=Time(epoch,format='mjd',precision=0).isot,
            source=a.source_id,G=a.phot_g_mean_mag,ra=co[j,0],dec=co[j,1],
            sep=sep,cross=err@cross,sigma=sigma,earth=earth_radius,
            margin=(sep-event_radius)/sigma,seconds=timing,elong=elong,
            speed=norm(rate)/24,km_per_second=norm(rate)*r[j]*AU/AS/86400))
    return result

def run():
    f=model('updated')
    rec=[]
    for y in [2027,2028,2029]:
        try:rec.extend(process(f,y))
        except requests.RequestException as exc:print('missing',y,type(exc).__name__,flush=True)
    if not rec:print('no close approaches in available fields');return
    d=pd.DataFrame(rec).sort_values('margin')
    d.to_csv(DATA/'appulses.csv',index=False)
    print('within 1.5 arcsec',len(d),'intersecting',sum(d.margin<=0),'within one sigma',sum(d.margin<1))
    print(d.nsmallest(10,'margin').round(5).to_string(index=False))
if __name__=='__main__':run()
