"""Compare archived positions with a moving target. A label is not a beam solution."""
from radio_orbit import *
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar


def distance(ra,dec,r,d):
    x=np.sin(.5*np.radians(np.asarray(ra)-r))**2
    a=np.sin(.5*np.radians(np.asarray(dec)-d))**2+np.cos(np.radians(dec))*np.cos(np.radians(d))*x
    return 2*np.degrees(np.arcsin(np.sqrt(np.clip(a,0,1))))


def compare():
    sched=pd.read_csv(FIG/'scans.csv')
    t=np.arange(60980.,61031.,.5)
    p=np.vstack([query(x+2400000.5,'track') for x in np.array_split(t,3)])
    vector=CubicSpline(t,p,axis=0)
    rows=[]
    for key in MONTHS[1:]:
        cat=scans(key)
        for item in sched[sched.month==key].itertuples():
            sky=cat[cat.scan==item.scan].drop_duplicates(['ra','dec'])
            offsets=distance(sky.ra*15,sky.dec,item.jpl_ra,item.jpl_dec)
            f=lambda time:distance(item.ra*15,item.dec,*vector(time)[:2])
            j=np.argmin(distance(item.ra*15,item.dec,p[:,0],p[:,1]))
            optimum=minimize_scalar(f,bounds=(t[max(0,j-1)],t[min(len(t)-1,j+1)]),method='bounded',
                                  options={'xatol':1.e-7})
            zero=f(item.mjd+item.duration/2/86400)
            exact=distance(item.ra*15,item.dec,item.jpl_ra,item.jpl_dec)
            rows.append(dict(utc=item.utc,month=key,scan=item.scan,beams=item.beams,
                nominal_ra=item.ra*15,nominal_dec=item.dec,jpl_ra=item.jpl_ra,jpl_dec=item.jpl_dec,
                sep_deg=exact,nearest_label_deg=offsets.min(),furthest_label_deg=offsets.max(),
                interp_check_arcsec=abs(exact-zero)*3600,closest_utc=Time(optimum.x,format='mjd').isot,
                closest_arcmin=optimum.fun*60,delta_days=item.mjd-optimum.x))
    d=pd.DataFrame(rows)
    # Confirm the spline minimum with an independent direct evaluation
    # at each distinct estimated epoch. The spline only locates the epoch.
    dates=np.unique(d.closest_utc)
    sky=query(Time(dates.astype('U'),format='isot',scale='utc').jd,'nearest')
    ra,dec=sky[np.searchsorted(dates,d.closest_utc),:2].T
    d['direct_arcsec']=3600*distance(d.nominal_ra,d.nominal_dec,ra,dec)
    print(d.groupby(d.utc.str[:10]).agg({'sep_deg':['min','max'],'nearest_label_deg':'min',
        'closest_utc':'first','direct_arcsec':'max','interp_check_arcsec':'max'}).to_string())
    d.to_csv(FIG/'pointing.csv',index=False,float_format='%.12g')
    return d


if __name__=='__main__':compare()
