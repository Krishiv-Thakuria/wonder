"""Check low angular rates against foreground objects near stationary points."""
from dad_tracks import sample,base,pd,np,AS,vec,norm
from season_identify import lookup,ROOT
from scipy.spatial import cKDTree
import argparse,time,requests


def candidates():
    a=pd.read_csv(base/'ranges.csv').merge(pd.read_csv(base/'screen.csv')[['key','nearest','median']],on='key')
    z=a[(~a.itf)&a.mpcid.isna()&(a['median'].fillna(999)>5)&(a.rms<.4)&(a.Hbright<6.35)&
        (a.rmax>30)&(a.V<23.8)].copy()
    z['score']=z.Hmid+4*z.rms+z.err
    return z.sort_values('score').reset_index(drop=True)


def unique(x,d):
    selected=[]
    for r in x.itertuples():
        q=d[d.key==r.key]
        if any(abs(r.mjd-p.mjd)<3.5 and AS*norm(vec(r.ra,r.dec)-vec(p.ra,p.dec))<120 for p in selected):continue
        selected.append(r)
        h=q.iloc[np.argmin(abs(q.mjd-r.mjd))].copy()
        h['id']=str(r.Index)+'-'+str(r.movid)
        yield r,h


def read(t,r,h):
    out=[]
    for line in t.splitlines():
        v=[s.strip() for s in line.split('|')]
        if line.startswith('#') or len(v)<10:continue
        try:
            dd=float(v[7])
            speed=np.hypot(float(v[8]),float(v[9]))
            err=np.hypot(float(v[8])-r.east,float(v[9])-r.north)
            out.append(dict(key=r.key,source=h.id,object=v[1],number=v[0],speed=speed,
                         delta=err,dx=float(v[8]),dy=float(v[9]),offset=dd,deltaV=float(v[5])-r.V))
        except ValueError:continue
    return out


def run(limit):
    x=candidates()
    d=sample()
    targets=list(unique(x,d))
    print('groups',len(x),'separate sites',len(targets),flush=True)
    print(x.groupby(x.key.str.split('_').str[0]).size().nlargest(5),flush=True)
    folder=base/'foreground'
    folder.mkdir(exist_ok=True)
    allrows=[]
    rows=[]
    failures=0
    for r,h in targets[:limit]:
        if (ROOT/'halt').exists() or (base/'stop').exists():break
        cached=(folder/(h.id+'.txt')).exists()
        try:
            txt=lookup(h,folder)
            result=read(txt,r,h)
            failures=0
        except (requests.RequestException,ValueError) as exc:
            failures+=1
            if failures>=3 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(35)
            print('unavailable',r.movid,str(exc)[:70],flush=True)
            continue
        rows.append(dict(key=r.key,movid=r.movid,expid=h.expid,source=h.id,mjd=h.mjd,ra=h.ra,dec=h.dec,V=r.V,
                         Hproxy=r.Hmid,catalog=len(result)))
        pd.DataFrame(rows).to_csv(base/'queries.csv',index=False)
        allrows.extend(result)
        if allrows:pd.DataFrame(allrows).to_csv(base/'foreground.csv',index=False)
        print(r.movid,round(r.Hmid,2),round(r.V,2),[(i['object'],i['number'],i['offset'],round(i['delta'],2)) for i in result],flush=True)
        if not cached:time.sleep(17)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=75)
    run(p.parse_args().limit)
