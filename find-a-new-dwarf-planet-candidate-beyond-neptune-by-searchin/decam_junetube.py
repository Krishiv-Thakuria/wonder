"""Go back to individual W84 measurements along a predicted arc of positions."""
from decam_junesearch import *
from survey_api import nsc,write
import requests,hashlib,time
home=folder/'slits'
def jobs(s,d,n):
    q=d[d.night==n]
    assert len(q)
    t=q.mid.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
    ra,dec=lonlat(u)
    lo,hi=ra.min()-.003,ra.max()+.003
    edges=np.linspace(lo,hi,1+int(np.ceil((hi-lo)/.38)))
    for left,right in sorted(zip(edges[:-1],edges[1:]),key=lambda e:abs(np.mean(e)-np.median(ra))):
        i=(ra>=left-.003)&(ra<right+.003)
        if not i.any():continue
        # Skip segments outside all pointings in this group.
        proj=vec(q.ra,q.dec)
        if np.min(norm(u-proj)[i])*AS>4010:continue
        a,b=np.polyfit(ra[i],dec[i],1)
        delta=dec[i]-a*ra[i]-b
        x=(left+right)/2
        y=a*x+b
        pad=7.5/3600.
        width=np.max(abs(delta))+pad
        radius=np.sqrt(1.+a*a)*(right-left)/2+width+.005
        sql=('select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,fwhm,flags,measid,objectid,exposure,filter '
             'from nsc_dr2.meas where '
             f'q3c_radial_query(ra,dec,{x:.8f},{y:.8f},{radius:.8f}) '
             f'and mjd between {q.mjd.min()-.0001:.7f} and {q.mjd.max()+.0001:.7f} '
             f'and abs(dec-({y:.8f})-(ra-{x:.8f})*({a:.9f}))<{width:.8f} '
             f'and ra between {left-.00001:.8f} and {right+.00001:.8f} '
             'and mag_auto between 19.0 and 25.1 and flags<8 limit 20000')
        yield sql,n,x,width*3600.
def run(nights,limit=90):
    d=pd.read_csv(p/'all_visits.csv')
    a=pd.read_csv(p/'constrained.csv')
    s=a[a.delta<13]
    home.mkdir(exist_ok=True)
    parts=[]
    end=time.monotonic()+60*limit
    failed=0
    def stop():return (ROOT/'halt').exists() or (home/'stop').exists() or time.monotonic()>end
    for night in nights:
        for sql,n,x,w in jobs(s,d,night):
            if stop():return
            path=home/(str(n)+'-'+hashlib.sha256(sql.encode()).hexdigest()[:12]+'.csv.gz')
            fresh=not path.exists()
            try:
                if fresh:
                    print('query',n,round(x,4),round(w,2),flush=True)
                    data=nsc(sql,timeout=186)
                    if not data.startswith(b'mjd,ra,dec') or data.count(b'\n')>=20000:raise ValueError(data[:80])
                    write(path,data)
                z=pd.read_csv(path)
                print('positions',n,len(z),flush=True)
                failed=0
            except (ValueError,requests.RequestException) as err:
                failed+=1
                print('partial',n,type(err).__name__,str(err)[:100],flush=True)
                if failed>=2 or getattr(getattr(err,'response',None),'status_code',0) in [401,403,429]:return
            if fresh:time.sleep(147)
if __name__=='__main__':run([57453,57454,57873,57452,57981])
