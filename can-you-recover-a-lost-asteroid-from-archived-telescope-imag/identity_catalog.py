"""Query both moving-object services without a magnitude or uncertainty cut.
Use serial requests, a disk cache per service, and exposure midpoints at I41.
"""
import csv
import json
import time
import urllib.parse
import urllib.request
import sys
from pathlib import Path
from datetime import datetime, timezone

CACHE = Path('data/identity')
OUT = Path('evidence/identity')
SOURCE = Path('evidence/astrometry-ZTF.csv')
JPL_FRAMES = [20,13,0,25,11,4]
TARGET = '2022 OC'
for directory in (CACHE, OUT):
    directory.mkdir(exist_ok=True, parents=True)
with SOURCE.open() as stream:
    FRAMES = list(csv.DictReader(stream))

def sexa(deg, hours=False):
    s = int(round(abs(deg) * 3600 * 100 / (15 if hours else 1)))
    a, rem = divmod(s,360000)
    b, rem = divmod(rem,6000)
    return ('M' if deg < 0 else '') + f'{a:02d}-{b:02d}-{rem/100:05.2f}'

def query(row, service):
    ra, dec = float(row['ra_deg']), float(row['dec_deg'])
    dt = datetime.fromisoformat(row['mid_utc'].replace('Z','+00:00'))
    jd = dt.timestamp() / 86400 + 2440587.5
    if service == 'skybot':
        base = 'https://ssp.imcce.fr/webservices/skybot/api/conesearch.php'
        args = {'-ep':f'{jd:.9f}', '-ra':f'{ra:.8f}', '-dec':f'{dec:.8f}',
                '-rd':'1', '-observer':row['stn'], '-filter':'0',
                '-output':'basic','-mime':'json'}
    elif service == 'jpl':
        base='https://ssd-api.jpl.nasa.gov/sb_ident.api'
        args={'mpc-code':row['stn'], 'obs-time':datetime.fromtimestamp(round(dt.timestamp()), timezone.utc).strftime('%Y-%m-%d_%H:%M:%S'), 'fov-ra-center':sexa(ra,True),
              'fov-dec-center':sexa(dec), 'fov-ra-hwidth':'0.5','fov-dec-hwidth':'0.5',
              'two-pass':'true', 'mag-required':'false'}
    else:
        raise ValueError(service)
    return base+'?'+urllib.parse.urlencode(args)

def read(row,service,online=False):
    dest = CACHE / f"{service}-{row['ff']}.json"
    if dest.exists():
        return json.loads(dest.read_bytes())
    if not online: raise FileNotFoundError(dest)
    url = query(row, service)
    with urllib.request.urlopen(url, timeout=180) as response:
        data = json.load(response)
    if service == 'skybot':
        if not isinstance(data,list) or not data or 'Name' not in data[0]:
            raise ValueError(str(data)[:200])
    elif 'n_second_pass' not in data or len(data.get('data_second_pass',[])) != int(data['n_second_pass']):
        raise ValueError(str(data)[:300])
    dest.write_text(json.dumps(data))
    return data

def fetch(service):
    if service not in ('skybot','jpl'):
        raise ValueError('pass skybot or jpl')
    failed=[]
    indices = JPL_FRAMES if service=='jpl' else range(len(FRAMES))
    for i in indices:
        h = FRAMES[i]
        if (CACHE/f"{service}-{h['ff']}.json").exists():continue
        try:
            data=read(h, service, True)
            print(h['ff'],service,len(data) if service=='skybot' else data['n_second_pass'],flush=True)
        except Exception as error:
            failed.append(h['ff'])
            print(h['ff'], error, flush=True)
            time.sleep(6)
        time.sleep(1.2)
    if failed:
        raise SystemExit(f'Retry to resume {service} for {failed}')

if __name__ == '__main__':
    fetch(sys.argv[1])
