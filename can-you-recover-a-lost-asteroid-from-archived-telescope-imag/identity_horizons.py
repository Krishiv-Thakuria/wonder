"""High-precision tie-breaker for the target and the most relevant alternatives."""
from datetime import datetime
import time
import urllib.parse
import urllib.request
import json
import csv
import statistics

from identity_catalog import FRAMES, TARGET, CACHE, OUT
from identity_compare import write, separation, observed

def times():
    return [datetime.fromisoformat(row['mid_utc']).timestamp()/86400+2440587.5 for row in FRAMES]

def fetch(name):
    filename=CACHE/('horizons-'+name.replace(' ','')+'.json')
    if not filename.exists():
        options=dict(COMMAND='DES='+name+';',CENTER='I41',EPHEM_TYPE='OBSERVER',
                     QUANTITIES='1,3,9,36,37',CSV_FORMAT='YES',ANG_FORMAT='DEG',
                     CAL_FORMAT='JD',EXTRA_PREC='YES',TLIST_TYPE='JD',TIME_TYPE='UT')
        params={k:"'"+v+"'" for k,v in options.items()}
        params['TLIST']=' '.join(f"'{jd:.9f}'" for jd in times())
        url='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(dict(format='json',**params))
        time.sleep(1)
        with urllib.request.urlopen(url,timeout=90) as response:
            doc=json.load(response)
        if 'error' in doc:raise ValueError(doc['error'])
        if '$$SOE' not in doc['result']:raise ValueError(doc['result'][:450])
        filename.write_text(json.dumps(doc))
    return json.loads(filename.read_text())['result']

def evaluate(name):
    doc=fetch(name)
    lines=doc.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    rows=[]
    for record,h,jd in zip(csv.reader(lines),FRAMES,times(),strict=True):
        assert abs(float(record[0])-jd)<1.e-7
        pos=(float(record[3]),float(record[4]))
        sep=separation(observed(h),pos)
        rows.append(dict(name=name,ff=h['ff'],ra_deg=pos[0],dec_deg=pos[1],
                         sep_arcsec=sep,east_arcsec_h=float(record[5]),north_arcsec_h=float(record[6]),
                         v=float(record[7]),major_3sigma_arcsec=float(record[11]),minor_3sigma_arcsec=float(record[12])))
    print(name,doc.splitlines()[2],flush=True)
    print('min, median, max',min(r['sep_arcsec'] for r in rows),statistics.median(r['sep_arcsec'] for r in rows),
          max(r['sep_arcsec'] for r in rows),'major 3sig max',max(r['major_3sigma_arcsec'] for r in rows),
          'min sep/major3sig',min(r['sep_arcsec']/r['major_3sigma_arcsec'] for r in rows),flush=True)
    return rows

if __name__=='__main__':
    rows=[]
    for name in (TARGET,'2019 YV50','2014 XT6','2025 WZ5','2017 TR14','2015 XY387'):
        rows.extend(evaluate(name))
    write('horizons.csv',rows)
