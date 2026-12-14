"""Fetch bounded sky samples from the public ALeRCE ZTF TAP service."""
import argparse,hashlib,time,gzip
from io import BytesIO
import requests
import pandas as pd
from sky import DATA

root=DATA/'ztf'
tap='https://tap.alerce.online/tap/sync'
cols='d.candid,d.oid,d.mjd,d.ra,d.dec,d.fid,d.magpsf,d.sigmapsf,d.rb,d.drb,d.distnr,d.diffmaglim,d.isdiffpos'


def query(sql,limit=150000):
    params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','MAXREC':str(limit),'QUERY':sql}
    with requests.post(tap,data=params,stream=True,timeout=(25,110)) as res:
        res.raise_for_status()
        data=bytearray()
        for chunk in res.iter_content(65536):
            data.extend(chunk)
            if len(data)>40_000_000:raise ValueError('large response')
    if not data.endswith(b'\n') or b'<?xml' in data or b'QUERY_STATUS' in data:
        raise ValueError(bytes(data[:300]))
    if data.count(b'\n')>=limit:raise ValueError('possible truncated table')
    return bytes(data)


def cone(ra,dec,r,join=True):
    if join:
        fields='o.ndet,o.deltajd,'+cols
        src='ztf.object AS o JOIN ztf.detection AS d ON o.oid=d.oid'
        center='o.meanra,o.meandec'
        cuts='o.deltajd<0.6 AND '
    else:
        fields=cols
        src='ztf.detection AS d'
        center='d.ra,d.dec'
        cuts=''
    return f"SELECT {fields} FROM {src} WHERE {cuts}1=CONTAINS(POINT('ICRS',{center}),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r:.7f})) AND d.isdiffpos=1 AND d.magpsf>14 AND d.magpsf<22"


def path(sql):
    return root/(hashlib.sha256(sql.encode()).hexdigest()[:16]+'.csv.gz')


def fetch(sql):
    p=path(sql)
    if p.exists():return pd.read_csv(p)
    root.mkdir(parents=True,exist_ok=True)
    raw=query(sql)
    a=pd.read_csv(BytesIO(raw))
    if not set(['ra','dec','mjd','oid','candid']).issubset(a):raise ValueError(raw[:300])
    if len(a) in (1000,2000,5000,10000,20000,50000,100000):raise ValueError('possible truncated table')
    tmp=p.with_suffix('.part')
    tmp.write_bytes(gzip.compress(raw,compresslevel=3))
    tmp.replace(p)
    return a


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('ra',type=float)
    cli.add_argument('dec',type=float)
    cli.add_argument('radius',type=float)
    cli.add_argument('--all',action='store_true')
    a=cli.parse_args()
    t=time.monotonic()
    sql=cone(a.ra,a.dec,a.radius,not a.all)
    print(sql,flush=True)
    d=fetch(sql)
    print(path(sql).name,'rows',len(d),'objects',d.oid.nunique(),'visits',d.mjd.nunique(),
          'dates',d.mjd.astype(int).nunique(),'seconds',round(time.monotonic()-t,2))
    print(d.head(3).to_string(index=False))
