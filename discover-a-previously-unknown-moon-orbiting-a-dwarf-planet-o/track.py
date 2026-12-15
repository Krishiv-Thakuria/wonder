"""Check archival pointings along NT33's path without relying on target names."""
from pathlib import Path
import subprocess,urllib.parse,csv,datetime
import numpy as np
def track():
    p=Path('data/track.txt')
    p.parent.mkdir(exist_ok=True)
    if not p.exists():
        params=dict(format='text',COMMAND="'444030;'",EPHEM_TYPE="'OBSERVER'",CENTER="'568@399'",START_TIME="'2001-01-01'",STOP_TIME="'2027-01-01'",STEP_SIZE="'1 d'",ANG_FORMAT="'DEG'",QUANTITIES="'1'",CSV_FORMAT="'YES'",CAL_FORMAT="'JD'",OBJ_DATA="'NO'")
        data=subprocess.check_output(['curl','-fsSL','--max-time','240','https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(params)])
        assert b'$$SOE' in data,data[:500]
        p.write_bytes(data)
    rows=p.read_text().split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    return np.array([[float(f[i]) for i in [0,3,4]] for f in csv.reader(rows)])
def check(path):
    a=track()
    a[:,1]=np.rad2deg(np.unwrap(np.deg2rad(a[:,1])))
    nearest=[]
    n=0
    with open(path,encoding='latin-1') as fp:
        for r in csv.DictReader(fp):
            try:
                jd=datetime.date.fromisoformat(r['date_obs']).toordinal()+1721424.5
                h,m,s=map(float,r['ut'].split(':'))
                jd+=(h+m/60+s/3600)/24
                i=int(jd-a[0,0])
                if i<0 or i>=len(a)-1:continue
                ra,dec=map(float,[r['ra'],r['dec']])
            except (ValueError,TypeError):continue
            if abs(dec-a[i,2])>1:continue
            _,x,y=a[i]+(jd-a[i,0])*(a[i+1]-a[i])
            d=3600*np.hypot(((ra-x+180)%360-180)*np.cos(np.deg2rad(y)),dec-y)
            if d<3600:
                nearest.append((round(d,2),r['koaid'],r['object'],r['targname'],r['camname']))
                n+=d<45
    print('within 45 arcsec',n,'nearest',sorted(nearest)[:10])
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:print(track()[::1000])
    else:check(sys.argv[1])
