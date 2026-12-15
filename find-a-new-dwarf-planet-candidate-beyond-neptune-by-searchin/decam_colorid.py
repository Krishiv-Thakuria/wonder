"""Check same-night color groups against independent long-duration positions and exposure-level data."""
from decam_colorfour import *
from survey_api import nsc,write
from decam_fixed import sql as fixed
import re
def data(i):
    w=work/f'{i:03d}'
    a=pd.read_csv(w/'four.csv')
    d=pd.read_csv(w/'positions.csv.gz')
    keys=list(dict.fromkeys(' '.join(a.sort_values('H').ids).split()))
    return w,a,d.set_index('id',drop=False).loc[keys].reset_index(drop=True)
def measure(d,w):
    p=w/'measure.csv.gz'
    if not p.exists():
        assert all(re.fullmatch(r'[0-9]+_[0-9]+',k) for k in d.id)
        names=','.join("'"+k+"'" for k in d.id)
        sql=('select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,fwhm,flags,measid,'
             'objectid,exposure,filter from nsc_dr2.meas where objectid in ('+names+')')
        try:
            raw=nsc(sql,timeout=180)
            if not raw.startswith(b'mjd,ra,dec'):raise ValueError(raw[:130])
            write(p,raw)
        except (ValueError,requests.RequestException) as e:
            print('unavailable',str(e)[:160],flush=True)
            if getattr(e,'response',None) is not None:print(e.response.text[:130],flush=True)
            return
    a=pd.read_csv(p)
    print('individual',len(a),'expected',d.ndet.sum(),flush=True)
    return a
def stationaries(d,w):
    for k in range(0,len(d),9):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        p=w/f'fixed-{k}.csv'
        if p.exists():continue
        x=d.iloc[k:k+9]
        q=fixed(x,.003)
        live=not file(q).exists()
        t=get(q)
        t.to_csv(p,index=False)
        if len(t):
            sep,j=cKDTree(vec(t.ra,t.dec)).query(vec(x.ra,x.dec))
            print(k,len(t),np.round(sep*AS,2),flush=True)
        if live:time.sleep(104)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('i',type=int)
    p.add_argument('--measure',action='store_true')
    p.add_argument('--fixed',action='store_true')
    args=p.parse_args()
    w,a,d=data(args.i)
    if args.measure:measure(d,w)
    if args.fixed:stationaries(d,w)
