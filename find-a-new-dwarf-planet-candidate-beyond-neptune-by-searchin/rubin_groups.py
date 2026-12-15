"""Select positive single-night groups spanning at least 8.64 minutes."""
from rubin_tap import *
from fink_archive import cones,ecliptic
from astropy.time import Time
from sky import AS,vec,basis,observer,norm
from tracks import reflex


def fields():
    c=cones()
    f=[(*c[k],.68 if k<3 else 1.25) for k in (1,2,50,49,32,31,15,48,16,30,28,7,65,24,47,46,29,9,11,58)]
    for off in [0,-5,5,-10,10,-16]:
        for ra in np.arange(290.,411.,5.):
            z=ra%360,round(float(ecliptic(ra)+off),4)
            if z[1]>9 or min(AS*norm(vec(*z)-vec(x,y))/3600 for x,y,r in f)<2:continue
            f.append((*z,2.1))
    return f


def sql(ra,dec,r):
    return joined(ra,dec,r).replace('l.decerr','l.decerr,l.reliability,l.isdipole,l.psfflux_flag,l.templateflux,l.scienceflux').replace('o.deltamjd<0.4','o.deltamjd BETWEEN 0.006 AND 0.4')


def path(i):return base/f'group-{i:03d}.csv'


def gather(i):
    target=fields()[i]
    print('request',i,target,flush=True)
    d=fetch(sql(*target))
    if len(d) in [1000,2000,5000,10000,20000,50000,100000]:raise ValueError('check response length')
    if d.measurement_id.duplicated().any():raise ValueError('repeated ID')
    if len(d):
        d=d[(d.ssobjectid.fillna(0)==0)&(d.psfflux>4.9*d.psffluxerr)&(d.psffluxerr>0)&
            (~d.isnegative)&(d.psfflux_flag==False)&(d.isdipole==False)].copy()
    d['mag']=31.4-2.5*np.log10(d.psfflux.values.astype(float))
    d['V']=d.mag+d.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    d['utc']=Time(d.mjd.values,format='mjd',scale='tai').utc.mjd if len(d) else 0.
    x=d[d.V.between(16.,24.4)].sort_values(['oid','utc'])
    a=x.groupby('oid')
    ok=(a.utc.max()-a.utc.min()>=.005)&(a.V.max()-a.V.min()<1.1)
    u=x[x.oid.isin(ok.index[ok])]
    print('kept',i,len(u),u.oid.nunique(),u.utc.astype(int).nunique(),flush=True)
    p=path(i)
    u.to_csv(p.with_suffix('.part'),index=False)
    p.with_suffix('.part').replace(p)


def collect(start,stop,minutes):
    end=time.monotonic()+minutes*60
    count=0
    for i in range(start,min(stop,len(fields()))):
        if path(i).exists():continue
        if (ROOT/'halt').exists() or (base/'stop').exists() or time.monotonic()>=end:break
        if sum(p.stat().st_size for p in base.glob('*'))>180e6:break
        try:
            gather(i)
            count=0
        except Exception as e:
            print('error',i,type(e).__name__,str(e)[:165],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            count+=1
            if count>=3:return
        time.sleep(24+count*45)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=130)
    p.add_argument('--minutes',type=int,default=160)
    a=p.parse_args()
    collect(a.start,a.stop,a.minutes)
