"""Point source measurements from the April 2013 DECam ecliptic visits."""
from survey_api import nsc,ROOT,write
from survey_fields import exposures
from sky import AS,norm,vec
from scipy.spatial import cKDTree
import time,numpy as np,pandas as pd,argparse,json
root=ROOT/'quad13'
site='W84'

def centers():
    yield 315.045,-17.89,.091
    for row in [0,1,-1,2,-2,3,-3]:
        for col in [0,1,-1,2,-2,3,-3]:
            if np.hypot(row,col)>3.8:continue
            yield round(315.+.245*col,4),round(-18.795+.232*row,4),.168

def request(i):
    x,y,r=list(centers())[i]
    sql=f"""select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,flags,asemi,bsemi,
    fwhm,class_star,ccdnum,measid,objectid,exposure from nsc_dr2.meas
    where q3c_radial_query(ra,dec,{x:.7f},{y:.7f},{r:.7f}) and mjd between 56398 and 56402
    and filter='r' and flags<=3 and mag_auto between 15.5 and 22.90
    and magerr_auto between .001 and .23"""
    return ' '.join(sql.split())

def frames():
    d=exposures()
    return d[d.mjd.between(56398.,56402.)&(abs(d.ra-315.)<1.8)&(abs(d.dec+18.795)<1.75)&(d['filter']=='r')]

def get(i):
    path=root/f'{i:03d}.csv.gz'
    if not path.exists():
        raw=nsc(request(i),timeout=340)
        if not raw.startswith(b'mjd,ra,dec,') or b'ERROR' in raw or not raw.endswith(b'\n') or raw.count(b'\n')>=140000:
            raise ValueError(raw[:115])
        write(path,raw)
    return pd.read_csv(path)

def prepare(raw):
    d=raw.drop_duplicates('measid').merge(frames()[['exposure','expnum','exptime']],on='exposure',validate='many_to_one')
    d['mjd']=d.mjd+d.exptime/172800.
    d['V']=d.mag_auto+.31
    d=d.sort_values(['mjd','measid']).reset_index(drop=True)
    pairs=cKDTree(vec(d.ra,d.dec)).query_pairs(.79/AS,output_type='ndarray')
    fixed=np.unique(pairs[np.abs(d.mjd.values[pairs[:,0]]-d.mjd.values[pairs[:,1]])>.35])
    a=d.drop(index=fixed)
    return a[(a.bsemi>.40*a.asemi)&a.fwhm.between(.47,2.9)].reset_index(drop=True)

def run(start,stop):
    root.mkdir(exist_ok=True,parents=True)
    errors=0
    for i in range(start,min(stop,len(list(centers())))):
        if (ROOT/'halt').exists() or (root/'stop').exists():return
        if sum(f.stat().st_size for f in root.glob('*.gz'))>280e6:return
        flag=root/f'{i:03d}.json'
        if flag.exists():continue
        try:
            print('cone',i,list(centers())[i],flush=True)
            y=get(i)
            d=prepare(y)
            info=dict(tile=i,total=len(y),kept=len(d),counts=d.mjd.astype(int).value_counts().to_dict())
            flag.write_text(json.dumps(info))
            print(info,flush=True)
            errors=0
        except Exception as e:
            errors+=1
            print(type(e).__name__,str(e)[:150],flush=True)
            if errors>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(42+75*errors)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=22)
    a=p.parse_args()
    run(a.start,a.stop)
