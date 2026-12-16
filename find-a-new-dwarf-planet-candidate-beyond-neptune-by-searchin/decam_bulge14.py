"""Follow the published R209 second-season hypothesis in all available NSC measurement rows."""
from decam_bulgeobs import *
from decam_predict13 import solution
from survey_api import nsc,write,ROOT
from sky import vec,AS,norm
import time,requests
days=[56831,56814,56839,56840,56788,56789]
path=directory/'detail'
def plan():
    return pd.read_csv(Path('measurements')/'galactic2013'/'windows.csv')
def fetch():
    path.mkdir(exist_ok=True,parents=True)
    g=solution('long')
    q=plan()
    for day in days:
        if (ROOT/'halt').exists() or (directory/'stop').exists():return
        p=path/f'{day}.csv.gz'
        if p.exists():continue
        x=q[q.night==day]
        pos,c,_=g.predict(x.mid.to_numpy(),'W84')
        ra,dec=pos.mean(axis=0)
        half=max(AS*norm(vec(*pos.T)-vec(ra,dec)))
        r=(half+21.)/3600
        sql=('select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,flags,asemi,bsemi,fwhm,class_star,ccdnum,measid,objectid,exposure,filter '
            f'from nsc_dr2.meas where q3c_radial_query(ra,dec,{ra:.8f},{dec:.8f},{r:.8f}) '
            f'and mjd between {x.mjd.min()-.002:.6f} and {x.mjd.max()+.003:.6f} limit 42000')
        print(day,'query',round(half,2),len(x),flush=True)
        raw=nsc(sql,timeout=210)
        if not raw.startswith(b'mjd,ra,dec') or raw.count(b'\n')>=42000:raise ValueError(raw[:180])
        write(p,raw)
        print(day,'received',raw.count(b'\n')-1,flush=True)
        review(g,p,x)
        time.sleep(82)
def review(g,p,x):
    b=pd.read_csv(p).merge(x[['mid','expnum','exposure']],on='exposure')
    if not len(b):
        print(p.name,'no coverage',flush=True)
        return
    t,j=np.unique(b.mid,return_inverse=True)
    y,c,_=g.predict(t,'W84')
    b['distance']=AS*norm(vec(*y[j].T)-vec(b.ra,b.dec))
    b['sigma']=np.sqrt(np.linalg.eigvalsh(c)[j,1])
    a=b.sort_values('distance').drop_duplicates('exposure')
    print(p.name,'coverage',len(a),'within 1 arcsec',sum(a.distance<1.),flush=True)
    print(a[['mid','expnum','objectid','mag_auto','magerr_auto','flags','distance','sigma']].head(5).round(4).to_string(index=False),flush=True)
    return b
if __name__=='__main__':fetch()
