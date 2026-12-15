"""Use the SkyMapper public mirror of NSC DR2 for selected older DECam fields."""
from reflex_nsc import *
from skymapper import get,cone,file
dest=where/'anu'
def query(x,v,rad=1.2):
    mags=['g','r','i','z','vr']
    select=','.join(b+part for b in mags for part in ['mag','err'])
    ok=' OR '.join(f"({b}mag BETWEEN {v-shift-1.16:.4f} AND {min(24.6,v-shift+1.16):.4f} AND {b}err BETWEEN 0.001 AND 0.22)" for b,shift in zip(mags,[-.43,.30,.54,.68,.10]))
    return ('SELECT id,ra,dec,mjd,raerr,decerr,ndet,asemi,bsemi,fwhm,flags,'+select+
           ' FROM ext.nsc_dr2 WHERE ndet=1 AND nphot=1 AND flags<=3 AND fwhm BETWEEN 0.4 AND 2.8'
           ' AND bsemi>0.5*asemi AND ('+ok+') AND '+cone(x.ra,x.dec,rad,'ra','dec'))
def data(k,p,a):
    r=p.loc[k]
    v=a.loc[int(r.i)].mag
    return query(r,v)
def tables():
    return pd.read_csv(where/'plan.csv'),pd.read_csv(out/'groups.csv',dtype={'name':str})
def frame(k,ex):
    p,a=tables()
    b=get(data(k,p,a))
    bands=['g','r','i','z','vr']
    b['mag']=b[[v+'mag' for v in bands]].min(axis=1)
    b['err']=b[[v+'err' for v in bands]].min(axis=1)
    return prepare(b,ex,wide=True).sort_values(['mjd','id']).reset_index(drop=True)
def run(last):
    dest.mkdir(exist_ok=True,parents=True)
    p,a=tables()
    ex=all_visits()
    failures=0
    order=[1,2,3,4,5,0]+[j for j in p.index if j>=6]
    for j in order[:last]:
        flag=dest/f'{j:02d}.json'
        if flag.exists():continue
        if (ROOT/'halt').exists() or (out/'stop').exists() or (dest/'stop').exists():return
        if sum(file(data(i,p,a)).stat().st_size for i in p.index if file(data(i,p,a)).exists())>120e6:return
        try:
            q=data(j,p,a);cached=file(q).exists()
            print('request',j,flush=True)
            d=frame(j,ex)
            info=dict(tile=j,group=int(p.loc[j].i),rows=len(d),exposures=d.expnum.nunique(),
                      nights=d.mjd.astype(int).nunique(),bytes=file(q).stat().st_size)
            print(info,flush=True)
            flag.write_text(json.dumps(info,default=int))
            failures=0
            if not cached:time.sleep(74)
        except (ValueError,requests.RequestException,KeyError) as exc:
            print(type(exc).__name__,str(exc)[:170],flush=True)
            failures+=1
            if failures>=2 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(100)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=18)
    run(p.parse_args().limit)
