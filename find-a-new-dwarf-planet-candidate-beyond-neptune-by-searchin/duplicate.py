"""Audit near neighbours for exposure-level duplication, including offsets."""
from sky import AS,DATA,rows,vec,norm,basis,dot
from pathlib import Path
import json,re,time,requests,subprocess,io
import numpy as np,pandas as pd

def archive(name):
    from sky import dtype
    name=re.sub(r'^\((\d+)\).*',r'\1',name)
    clean=re.sub(r'[^a-zA-Z0-9_-]','_',name)
    path=DATA/(clean+'.obs80')
    if not path.exists():
        time.sleep(15)
        url='https://data.minorplanetcenter.net/api/get-obs'
        q={'desigs':[name],'output_format':['OBS80']}
        r=requests.get(url,json=q,timeout=90)
        if r.status_code==429: raise SystemExit('rate limited')
        if r.status_code in (400,403,405,502):
            time.sleep(15)
            r=requests.post(url,json=q,timeout=90)
        if r.status_code==429:raise SystemExit('rate limited')
        r.raise_for_status()
        path.write_text(r.json()[0]['OBS80'])
    raw=subprocess.run([str((DATA/'parse').resolve())],input=path.read_bytes(),stdout=subprocess.PIPE,check=True)
    return np.frombuffer(raw.stdout,dtype=dtype)

def run():
    d=pd.read_csv(DATA/'neighbors.csv',keep_default_na=False)
    d=d[(d['max']-d['min']<12)|(d['max']<120)]
    groups=json.load(open(DATA/'anchor_ids.json'))
    obs=rows()
    out=[]
    print('selected',len(d),flush=True)
    for r in d.sort_values('max').itertuples():
        a=obs[groups[r.id]]
        try: b=archive(r.other)
        except (ValueError,IndexError,KeyError,TypeError,requests.RequestException) as err:
            print(r.name,r.other,'unavailable',str(err)[:100],flush=True)
            continue
        b=b[b['code']==a[0]['code']]
        if not len(b):continue
        dt=abs(a['mjd'][:,None]-b['mjd'])*86400
        j=dt.argmin(1)
        ok=dt.min(1)<1.5
        if not ok.any():continue
        q=b[j[ok]]
        u=vec(q['ra'],q['dec'])
        offset=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],vec(a['ra'][ok],a['dec'][ok])-u)
        scatter=norm(offset-np.median(offset,0)).max()
        rec=dict(track=r.name,designation=r.other,total=len(a),epochs=ok.sum(),unique=len(np.unique(j[ok])),
                 dt_max=dt.min(1)[ok].max(),east=np.median(offset[:,0]),north=np.median(offset[:,1]),scatter=scatter)
        out.append(rec)
        print(r.name,r.other,ok.sum(),len(a),np.median(offset,0).round(3),round(float(scatter),3),flush=True)
        pd.DataFrame(out).to_csv(DATA/'duplicate.csv',index=False)
if __name__=='__main__':run()
