"""Compare an entire SkyMapper sequence to independent JPL topocentric predictions."""
from sky_driftfit import *
import re
from astropy.time import Time

def predict(label,t,out):
    # Only submissions here are the catalog designation, observatory and times.
    if re.fullmatch('[1-9][0-9]{0,7}',label):code=label+';'
    elif re.fullmatch('[12][0-9]{3} [A-Z]{2}[0-9]*',label):code='DES='+label+';'
    else:raise ValueError('unsupported designation')
    assert len(t)<80 and np.all(np.diff(t)>0)
    p=out/(label.replace(' ','')+'-'+hashlib.sha256(np.asarray(t,dtype='<f8').tobytes()).hexdigest()[:16]+'.txt')
    if not p.exists():
        if stop():raise RuntimeError('halt')
        q=dict(format='json',COMMAND=f"'{code}'",CENTER=f"'{site}@399'",EPHEM_TYPE='OBSERVER',
           OBJ_DATA='NO',TLIST="'"+','.join('%.9f'%(x+2400000.5) for x in t)+"'",
           TLIST_TYPE='JD',TIME_TYPE='UT',ANG_FORMAT='DEG',QUANTITIES="'1,9,19,20'",EXTRA_PREC='YES',
           CSV_FORMAT='YES',TIME_DIGITS='FRACSEC')
        r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=q,timeout=(25,100))
        r.raise_for_status()
        s=r.json().get('result','')
        if '$$SOE' not in s:raise ValueError(s[:180])
        p.write_text(s)
    s=p.read_text()
    target=next(v for v in s.splitlines() if 'Target body name:' in v)
    print(target,next(v for v in s.splitlines() if 'Center-site name:' in v),flush=True)
    assert re.search(r'(?<![0-9])'+label+r'(?![0-9])',target)
    table=[row.split(',') for row in s.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()]
    dates=Time.strptime([row[0].strip() for row in table],'%Y-%b-%d %H:%M:%S.%f',scale='utc')
    assert len(table)==len(t) and max(abs(dates.mjd-t))<1.e-7
    return np.array([[float(v) for v in row[3:5]] for row in table])

def one(x,label,out):
    x=x.sort_values('mjd').copy()
    t,ix=np.unique(x.mjd,return_inverse=True)
    a=predict(label,t,out)[ix]
    x[['jplra','jpldec']]=a
    x['miss']=AS*norm(vec(*a.T)-vec(x.ra,x.dec))
    x['label']=label
    print(x.object_id.iloc[0],label,len(x),np.round([x.miss.min(),x.miss.median(),x.miss.max()],4),flush=True)
    return x

def run(minutes=145):
    s=drift/'jpl'
    s.mkdir(exist_ok=True)
    until=time.monotonic()+60*minutes
    bad=0
    while time.monotonic()<until and not stop():
        x=pd.read_csv(drift/'points.csv.gz')
        for f in sorted((drift/'skybot').glob('*.txt')):
            if stop() or time.monotonic()>until:return
            p=s/(f.stem+'.csv')
            if p.exists():continue
            y=x[x.object_id==int(f.stem)]
            if not len(y):continue
            hits=[v.split('|') for v in f.read_text().splitlines() if v.count('|')>=10 and not v.startswith('#')]
            if not hits:continue
            z=min(hits,key=lambda r:float(r[7]))
            if float(z[7])>6.:continue
            label=z[0].strip() if z[0].strip().isdigit() else z[1].strip()
            if not re.fullmatch('[1-9][0-9]{0,7}|[12][0-9]{3} [A-Z]{2}[0-9]*',label):continue
            try:
                a=one(y,label,s)
                a.to_csv(p,index=False)
                bad=0
            except (ValueError,requests.RequestException) as e:
                print(type(e).__name__,str(e)[:120],flush=True)
                bad+=1
                if bad>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(48+bad*80)
        time.sleep(70)
if __name__=='__main__':run()
