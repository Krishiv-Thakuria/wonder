"""Compare the ZTF-only orbit at the actual observation epochs of shortlisted
short-arc asteroids. This is a nominal extrapolation check, not orbit linking.
"""
import csv
import json
import time
from pathlib import Path

import numpy as np
from astropy.time import Time
from history import historic
from identity_catalog import OUT
from identity_compare import write, separation
from orbit import Model

def records():
    with (OUT/'mpcorb.csv').open() as f:
        names=[row['name'] for row in csv.DictReader(f) if 'day' in row['arc']]
    result=[]
    for name in names:
        filename=Path('data')/(name.replace(' ','')+'.ades')
        if not filename.exists():
            time.sleep(1.1)
        rows=historic(name)
        keep=[r for r in rows if r['Obstype']=='optical' and r['ra'] is not None and
              r['dec'] is not None and not r.get('sys') and not r.get('deprecated')]
        if not keep:raise ValueError(name)
        print(name,len(rows),len(keep),flush=True)
        for row in keep:
            result.append(dict(name=name,stn=row['stn'],jd=Time(row['obstime']).jd,
                               ra=float(row['ra']),dec=float(row['dec']),id=row['obsid']))
    return result

def compare(rows):
    state=np.array(json.loads((OUT/'reverse.json').read_text())[0]['state'])
    model=Model(rows)
    predicted=model.predict(state)
    report=[]
    for name in sorted(set(r['name'] for r in rows)):
        matches=[(separation(p,(r['ra'],r['dec'])),r) for r,p in zip(rows,predicted) if r['name']==name]
        err=[m[0] for m in matches];times=[m[1]['jd'] for m in matches]
        closest=min(matches,key=lambda x:x[0])[1]
        report.append(dict(name=name,n=len(err),first=Time(min(times),format='jd').iso[:10],
                           last=Time(max(times),format='jd').iso[:10],min_arcsec=min(err),
                           median_arcsec=np.median(err),max_arcsec=max(err),nearest_obsid=closest['id']))
    report.sort(key=lambda x:x['median_arcsec'])
    print(report[:3],flush=True)
    write('short-arcs.csv',report)

if __name__=='__main__':compare(records())
