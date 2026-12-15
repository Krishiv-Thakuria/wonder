"""Validate grouped PS1 positions with the individual detection table."""
from pan_positions import *
from pan_search import out,site,cols as states
from pan_pairs import colors
from pathlib import Path
from sky import elements


def sources(ids):
    ids=sorted(set(int(x) for x in ids))
    if len(ids)>1:
        return pd.concat([sources([i]) for i in ids],ignore_index=True)
    params={'objID':str(ids[0]),'columns':'['+','.join(cols)+']','pagesize':5000}
    dest=folder/('positions-'+hashlib.sha256(str(params).encode()).hexdigest()[:18]+'.csv.gz')
    if not dest.exists():
        r=requests.get(url+'detection.csv',params=params,timeout=(20,160))
        r.raise_for_status()
        a=r.content
        if not a.lower().startswith(b'objid,') or not a.endswith(b'\n'):raise ValueError(a[:230])
        write(dest,a)
        print('checked',ids[0],flush=True)
        time.sleep(7)
    d=pd.read_csv(dest)
    assert set(d.objID)==set(ids)
    return d


def retrieve(i,k,base=out):
    w=base/f'{i:03d}'
    s=pd.read_csv(w/'orbits.csv').iloc[k]
    p=pd.read_csv(w/'positions.csv').set_index('id').loc[s.ids.split()]
    d=sources(p.objID)
    print('groups',len(p),'expected',p.nDetections.sum(),'detections',len(d))
    assert d.detectID.is_unique
    return s,p,d


if __name__=='__main__':
    for i in range(6):
        if not (out/f'{i:03d}'/'orbits.csv').exists():continue
        s,p,d=retrieve(i,0)
        print(d.groupby('objID').obsTime.agg(['size','min','max']).round(6).to_string())
