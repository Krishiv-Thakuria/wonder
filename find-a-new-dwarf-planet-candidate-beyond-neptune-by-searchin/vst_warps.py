"""Check VST gravity fits on independent Pan-STARRS1 warp images."""
from vst_extra import *
from ps1 import footprints,retrieve
from pathlib import Path
from astropy.time import Time

cases={666:6383,613:532,619:532,635:532}

def orbit(k):
    if k==0:
        a=pd.read_csv('measurements/vst-controls.csv')
        a=a[(a.name=='Gonggong')&(a.sep<.4)]
        d=pd.read_csv('measurements/gonggong.csv')
        q=pd.concat([a.assign(station=site),d.assign(station='W84')],ignore_index=True)
        st=d.iloc[0][cols].to_numpy(float)
        g=Fit(q.mjd,q.station.values,q.ra,q.dec,.20,epoch=d.epoch.iloc[0],limits=(54500.,62000.)).solve(st)
        path=base/'field0'/'warp-0'
        path.mkdir(exist_ok=True,parents=True)
        return path,g
    w=base/f'field{cases[k]}'
    f=pd.read_csv('measurements/vst-years-orbits.csv')
    p=f[f.field==cases[k]].set_index('case').loc[k]
    d=pd.read_csv('measurements/vst-years-fifth.csv')
    d=d[d.field==cases[k]]
    q=d[d.case==k]
    assert len(q)==5
    g=Fit(q.mjd,site,q.ra,q.dec,.22,epoch=p.epoch,limits=(54500.,62000.)).solve(p[cols].values.astype(float))
    path=w/f'warp-{k}'
    path.mkdir(exist_ok=True,parents=True)
    return path,g

def work(k,limit):
    path,g=orbit(k)
    print('trial',k,'rms',g.rms,flush=True)
    d=footprints(g,path)
    print('coverage',k,len(d),'dates',d.mjd.astype(int).nunique(),d['filter'].value_counts().to_dict(),flush=True)
    d=d[(d.badflag==0)&(d.sigmax<1.5)&(d['filter'].isin(['g','r','i','z']))].copy()
    d['score']=d.sigmax+d['filter'].map({'g':.20,'r':0,'i':.05,'z':.45})
    d=d.sort_values('score').drop_duplicates('mjd')
    d=d.assign(order=d.groupby(d.mjd.astype(int)).cumcount()).sort_values(['order','score'])
    print('selected',len(d),'days',d.mjd.astype(int).nunique(),flush=True)
    d.to_csv(path/'ordered.csv',index=False)
    for j,r in enumerate(d.head(limit).itertuples()):
        if (ROOT/'halt').exists() or (base/'stop').exists():break
        if sum(v.stat().st_size for v in base.glob('field*/warp*/*.fits'))>110e6:break
        if (path/r.shortname).exists():continue
        start=time.monotonic()
        p=retrieve(r,size=196,folder=path)
        print('retrieved',k,j,r.filter,r.mjd,r.sigmax,p.stat().st_size,flush=True)
        if time.monotonic()-start>1:time.sleep(8)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cases',type=int,nargs='+')
    p.add_argument('--limit',type=int,default=0)
    args=p.parse_args()
    errors=0
    for k in args.cases:
        if (ROOT/'halt').exists() or (base/'stop').exists():break
        try:
            work(k,args.limit)
            errors=0
        except Exception as e:
            print(k,type(e).__name__,str(e)[:135],flush=True)
            errors+=1
            if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429] or errors>=2:break
        time.sleep(18+errors*40)
