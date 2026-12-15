"""Search public Palomar Level 1 metadata along dwarf planet ephemerides."""
from ptf_frames import *
site='I41'   # Palomar 48-inch Schmidt

def coordinates(name,utc):
    t=tdb(utc)
    return unit(geocentric(name,t)+earth(t)-observer(utc,site))

from sky import unit
def inside(a,u):
    corners=[vec(a[f'ra{i}'],a[f'dec{i}']) for i in range(1,5)]
    center=unit(np.mean(corners,axis=0))
    edges=[]
    for x,y in zip(corners,corners[1:]+corners[:1]):
        w=unit(np.cross(x,y))
        edges.append(np.sum(w*u,axis=1)*np.sign(np.sum(w*center,axis=1))*AS)
    return np.min(edges,axis=0)

def fields(name):
    # Approximate center of the opposition in each calendar year.
    times=np.arange(55000.,57850.,365.25)
    t=np.repeat(times,37)+np.tile(np.arange(37)*10,len(times))
    dist=norm(geocentric(name,t)).reshape(len(times),37)
    u=times+np.argmin(dist,axis=1)*10
    pos=coordinates(name,u)
    return list(zip(u,*lonlat(pos)))

def select(name,year):
    t,x,y=fields(name)[year]
    q=meta(x,y,2.35,f'obsmjd BETWEEN {t-164:.1f} AND {t+164:.1f}')
    q=q[(q.seeing>0)&(q.seeing<=3.5)&q.afilename3.notna()&(q['filter'].isin(['R','g']))].copy()
    if not len(q):return q
    q['mjd']=q.obsmjd+30/86400.
    v=coordinates(name,q.mjd.values)
    q['px'],q['py']=lonlat(v)
    q['edge']=inside(q,v)
    q=q[q.edge>60].copy()
    q['day']=q.mjd.astype(int)
    q['id']=q.expid*100+q.ccdid
    q['score']=q.seeing+.5*q.airmass+.8*(q['filter']=='g')+.9*(q.infobits!=0)+.6*(q.moonalt>0)
    q=q.sort_values('score')
    return q

def run(names,years):
    nfail=0
    for name in names:
        for year in years:
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            p=folder/f'{name}-{year}.csv'
            if p.exists():continue
            try:
                a=select(name,year)
                print('field',name,year,len(a),'dates',a.day.nunique() if len(a) else 0,flush=True)
                if len(a):print(a.groupby(['ptffield','ccdid']).day.nunique().sort_values(ascending=False).to_dict(),flush=True)
                a.to_csv(p,index=False)
                nfail=0
            except Exception as e:
                nfail+=1
                print(name,year,type(e).__name__,str(e)[:160],flush=True)
                if nfail>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(60)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='+')
    p.add_argument('--years',nargs='+',type=int,default=[1,2,3,4,5,6])
    a=p.parse_args()
    run(a.names,a.years)
