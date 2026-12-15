"""Look for persistent Sloan counterparts at the two apparently new DAD links."""
from stripe_api import points,fields,folder,np,pd,time,requests
from dad_audit import data
from dad_result import out
from sky import AS,vec,norm
import argparse


def get():
    a,m=data(False)
    rows=[]
    for name in ['s42c14','s38345','083ef0','11742b','0da9d2','11aa51']:
        w=m[m.name==name].sort_values('mjd').iloc[0]
        ra,dec=round(w.ra,7),round(w.dec,7)
        print(name,ra,dec,flush=True)
        try:
            f=fields(ra,dec,.18)
            time.sleep(7)
            p=points(ra,dec,.13)
            d=p.merge(f[['fieldID','mjd_r','quality']],on='fieldID',how='left')
            d['anchor']=name
            rows.append(d)
            print(len(p),'detections',len(f),'frames',d.mjd_r.notna().sum(),'timed',flush=True)
            path=folder/'matches.csv'
            pd.concat(rows,ignore_index=True).to_csv(path,index=False)
        except (requests.RequestException,ValueError) as ex:
            print('failed',name,str(ex)[:80],flush=True)
            if getattr(getattr(ex,'response',None),'status_code',0) in (401,403,429):break
        time.sleep(12)
    return pd.concat(rows,ignore_index=True)


def report(d):
    a,m=data(False)
    results=[]
    for name,p in d.groupby('anchor'):
        w=m[m.name==name].sort_values('mjd').iloc[0]
        p=p[abs(p.mjd_r-w.mjd)>30].copy()
        r=AS*norm(vec(p.ra,p.dec)-vec(w.ra,w.dec))
        p['sep']=r
        z=p[(r<.5)&(p.psfMagErr_r<.25)].sort_values('sep').drop_duplicates('run')
        print(name,'independent runs',p.run.nunique(),'close',len(z),'nights',z.mjd_r.astype(int).nunique(),
              'span',round(z.mjd_r.max()-z.mjd_r.min(),2),'median offset',round(z.sep.median(),3),
              'median r',round(z.psfMag_r.median(),3),flush=True)
        results.append(z)
    return pd.concat(results,ignore_index=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    args=p.parse_args()
    path=out/'dad-four-sloan.csv'
    if args.live:
        d=get()
        d.to_csv(path,index=False)
    else:d=pd.read_csv(path)
    report(d)
