"""Read PTF point and epoch photometry from IRSA TAP."""
from ptf_frames import *
import pandas as pd
def query(sql,limit=100000):
    p=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=limit,QUERY=' '.join(sql.split()))
    key=hashlib.sha256(str(p).encode()).hexdigest()[:23]
    f=folder/('tap-'+key+'.gz')
    if not f.exists():
        folder.mkdir(exist_ok=True,parents=True)
        if (ROOT/'halt').exists() or (folder/'stop').exists():raise RuntimeError('paused')
        r=requests.get('https://irsa.ipac.caltech.edu/TAP/sync',params=p,timeout=(25,325))
        if not r.ok:print(r.text[:300],flush=True)
        r.raise_for_status()
        if r.content.lstrip().startswith(b'<') or len(r.content)>30e6:raise ValueError(r.content[:240])
        write(f,r.content)
        time.sleep(15)
    d=pd.read_csv(f,low_memory=False)
    if len(d)>=limit:raise ValueError('possible truncation')
    return d

if __name__=='__main__':
    d=query("SELECT table_name,description FROM TAP_SCHEMA.tables WHERE table_name LIKE 'ptf%'")
    print(d.to_string(index=False),flush=True)
    c=query("SELECT table_name,column_name FROM TAP_SCHEMA.columns WHERE table_name LIKE 'ptf%'")
    for n,g in c.groupby('table_name'):
        print(n,' '.join(g.column_name.tolist()),flush=True)
