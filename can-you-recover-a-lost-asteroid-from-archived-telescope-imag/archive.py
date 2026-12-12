from screen import *
from datetime import date,timedelta
import io,csv,time

def hor(s):
    p=dict(COMMAND='DES='+s['pdes']+';',CENTER='I41',EPHEM_TYPE='OBSERVER',START_TIME=str(date.fromisoformat(s['first_obs'])-timedelta(days=14)),STOP_TIME=str(date.fromisoformat(s['last_obs'])+timedelta(days=15)),STEP_SIZE='1 h',QUANTITIES='1,3,9,36,37',CSV_FORMAT='YES',ANG_FORMAT='DEG',CAL_FORMAT='JD',EXTRA_PREC='YES')
    j=json.loads(get('https://ssd.jpl.nasa.gov/api/horizons.api',dict(format='json',**{k:"'"+v+"'" for k,v in p.items()}),s['pdes'].replace(' ','')+'.json'))
    if 'error' in j: raise ValueError(j['error'])
    return j['result']
if __name__=='__main__':
    q=rank(screen());
    for s in q[:12]:
        try:
            h=hor(s); a,b=h.split('$$SOE'); print(s['pdes'],a[-320:],b[:355],flush=True)
        except Exception as e: print(repr(e),flush=True)
        time.sleep(1)
from scipy.interpolate import CubicSpline

def ephem(s):
    a=hor(s).split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    arr=np.array([[float(r[k]) if r[k].strip()!='n.a.' else np.nan for k in (0,3,4,5,6,7,11,12,13)] for r in csv.reader(a)])
    arr[:,1]=np.unwrap(arr[:,1],period=360)
    return CubicSpline(arr[:,0],arr[:,1:])

def coverage(s,side):
    eph=ephem(s); t=Time(s[side+'_obs']).jd; start,end=(t+1,t+15) if side=='last' else (t-14,t)
    # IBE overlap search around the entire path. Filter individual quadrants using the WCS.
    pts=eph(np.arange(start,end,.1)); ra,dec=np.mean(pts[:,:2],axis=0); size=2*np.max(np.abs(pts[:,:2]-[ra,dec])*[np.cos(np.deg2rad(dec)),1])+.15
    key=s['pdes'].replace(' ','')+'-'+side+'.csv'
    tab=get('https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',dict(POS='%.6f,%.6f'%(ra%360,dec),SIZE='%.4f'%size,WHERE=f'obsjd BETWEEN {start} AND {end}',ct='csv'),key).decode()
    if 'obsjd' not in tab: raise ValueError(tab[:150])
    hits=[]
    for row in csv.DictReader(io.StringIO(tab)):
        f=lambda x:float(row[x]); jd=f('obsjd')+f('exptime')/172800
        R,D,mx,my,v,sa,sb,pa=eph(jd)
        cd=np.array([[f('cd11'),f('cd12')],[f('cd21'),f('cd22')]])
        xy=np.linalg.solve(cd,[((R-f('crval1')+180)%360-180)*np.cos(np.deg2rad(D)),D-f('crval2')])
        if np.max(abs(xy))>1520:continue
        hits.append(dict(target=s['pdes'],side=side,jd=float(jd),ra=float(R%360),dec=float(D),V=float(v),east=float(mx),north=float(my),a3=float(sa),b3=float(sb),theta=float(pa),**{k:row[k] for k in ['obsdate','field','ccdid','qid','filefracday','filtercode','seeing','maglimit','exptime','infobits']}))
    return sorted(hits,key=lambda h:h['jd'])
