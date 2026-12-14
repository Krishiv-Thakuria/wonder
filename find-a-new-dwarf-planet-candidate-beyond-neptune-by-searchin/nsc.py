"""Small public NSC DR2 cone requests via the NOIRLab Data Lab TAP."""
from sky import DATA
import time,requests
def query(sql,name):
    path=DATA/('nsc-'+name+'.csv')
    if not path.exists():
        params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql)
        r=requests.get('https://datalab.noirlab.edu/tap/sync',params=params,timeout=180)
        r.raise_for_status()
        if b'<html' in r.content[:300] or b'<?xml' in r.content[:300]:raise RuntimeError(r.text[:450])
        path.write_bytes(r.content)
        time.sleep(6)
    return path
if __name__=='__main__':
    try:
        p=query("SELECT TOP 4 * FROM nsc_dr2.meas WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',342.112,1.809,0.005))",'sample')
        print(p.read_text()[:1000])
    except (requests.RequestException,RuntimeError) as err:
        print('NSC DR2 unavailable',str(err)[:250])
