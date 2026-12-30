"""Independent infrared test at optical eclipse times in the 48184317 field."""
import numpy as np
from astropy.table import Table
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
from common import fetch,C
from eclipse import shape,main

iers.conf.auto_download=False


def wise(strict=True,ra=222.7275,dec=-33.2085,label='test',radius=6,firstonly=False):
    cols='ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,ph_qual,cc_flags,saa_sep,moon_masked'
    q={'catalog':'neowiser_p1bs_psd','spatial':'Cone','objstr':f'{ra} {dec}',
       'radius':radius,'radunits':'arcsec','outfmt':1,'selcols':cols}
    path=fetch(C/f'wise_{label}.tbl',"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",params=q)
    d=Table.read(path,format='ascii.ipac').to_pandas().sort_values('mjd')
    print('NEOWISE rows',len(d))
    ok=(d.qual_frame>0)&(d.qi_fact>(.9 if strict else 0))&(d.saa_sep>0)
    if firstonly:
        ok &= (d.ph_qual.str[0]=='A')&(d.cc_flags.str[0]=='0')&(d.moon_masked.str[0]=='0')
    else:
        ok &= (d.ph_qual=='AA')&(d.cc_flags=='0000')&(d.moon_masked=='00')
    a=d[ok].copy()
    mjd=a.mjd.to_numpy()
    # NEOWISE explanatory supplement II.1.a, mjd column. Geocenter
    # suffices at this precision (low Earth orbit light time < 0.03 s).
    mjd=mjd-np.where(mjd<57196.47882488,1.57,.57)/86400.
    date=Time(mjd,format='mjd',scale='utc',location=EarthLocation.from_geocentric(0,0,0,unit="m"))
    a['t']=(date.tdb+date.light_travel_time(SkyCoord(ra,dec,unit='deg'))).jd-2457000
    a['visit']=(a.t.diff()>10).cumsum()
    return a.reset_index(drop=True)


def setup(t0,p,width,strict=True):
    a=wise(strict)
    u=(a.t-t0)/p
    a['phase']=u-np.rint(u)
    a['parity']=np.rint(u).astype(int)%2
    a['template']=shape(a.phase/width)
    print(len(a),'points',a.visit.nunique(),'visits')
    return a


def width_of(d,p):
    return np.median(d.width_min)/(2*(2*np.log(2))**(1/2.6)*p*1440)


def positional(a):
    from field import target
    from archive import cone
    from eclipse import WD
    cat=cone(target(WD,102)).set_index('source_id')
    for key,name in zip(('6205135244777941504','6205135244777941760','6205135244773951232'),
                        ('WD','red','field')):
        row=cat.loc[key]
        dt=2000+(a.t.to_numpy()+5455)/365.25-2016
        x=(a.ra-row.ra)*np.cos(np.radians(row.dec))*3600-dt*row.pmra/1000
        y=(a.dec-row.dec)*3600-dt*row.pmdec/1000
        print(name,'separation arcsec',np.round(np.percentile(np.hypot(x,y),[16,50,84]),3))


def fit(a,width,band,seed=359,trials=100000,power=2.6):
    # Profile out the unknown magnitude per visit. Test one positive
    # dimming coefficient at the optical epoch with fixed optical shape.
    y=a[band+'mpro'].to_numpy()
    w=a[band+'sigmpro'].to_numpy()**-2
    idx=a.visit.to_numpy()
    Z=np.eye(idx.max()+1)[idx]
    sw=Z.T@w
    avg=(Z.T@(y*w))/sw
    res=y-avg[idx]
    x=a.template.to_numpy()
    gx=x-((Z.T@(x*w))/sw)[idx]
    depth=gx@(res*w)/(gx@(gx*w))
    scores=Z.T@(gx*w*(res-gx*depth))
    err=np.linalg.norm(scores)/(gx@(gx*w))*np.sqrt(len(sw)/(len(sw)-1))
    stat=gx@(res*w)/np.sqrt(gx@(gx*w))
    # Independent rigid phase rotations per visit preserve spacing,
    # low-frequency variations and within-visit correlations under null.
    rng=np.random.default_rng(seed)
    n=0
    for j in range(0,trials,1000):
        u=(a.phase.to_numpy()+rng.random((min(1000,trials-j),len(sw)))[:,idx]+.5)%1-.5
        g=np.exp(-.5*abs(u/width)**power)
        den=(g*g)@w-((g@(Z*w[:,None]))**2)@(1/sw)
        sim=(g@(w*res))/np.sqrt(np.maximum(den,1.e-12))
        n+=(sim>=stat).sum()
    loo=[]
    for k in np.unique(idx):
        mask=idx!=k
        loo.append(np.sum(gx*w*res*mask)/np.sum(gx**2*w*mask))
    print(band,'mag',depth,'err',err,'frac',1-10**(-.4*depth),'p+',(n+1)/(trials+1),n,
          'visit omissions',min(loo),max(loo))
    a[band+'_delta']=res+((Z.T@(x*w))/sw)[idx]*depth
    return dict(band=band,N=len(y),visits=len(sw),depth_mag=depth,se=err,
                omission_min=min(loo),omission_max=max(loo),rotations=trials,exceed=n,
                p_plus=(n+1)/(trials+1))


def test(d,t0,p):
    width=width_of(d,p)
    results=[]
    for strict in [False,True]:
        a=setup(t0,p,width,strict)
        positional(a)
        for band in ['w1','w2']:
            results.append(dict(strict=strict,**fit(a,width,band)))
    return a,results


if __name__=='__main__':
    d,_,t0,p=main()
    test(d,t0,p)
