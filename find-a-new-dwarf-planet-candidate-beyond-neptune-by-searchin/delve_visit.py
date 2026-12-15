"""DECam catalog detections in DELVE DR2. Query small controls before expanding."""
from survey_api import ROOT,write,nsc
from pathlib import Path
import argparse,numpy as np,pandas as pd,time
dest=ROOT/'delve'
def sql(x,y,r,condition=''):
    fields=['quick_object_id','ra','dec','mjd_obs']
    fields += [f'{key}_{b}' for key in ('nepochs','expnum','exptime','mag_psf','magerr_psf','extended_class','flags','a_image','b_image') for b in 'griz']
    return 'select '+','.join(fields)+f' from delve_dr2.objects where q3c_radial_query(ra,dec,{x:.7f},{y:.7f},{r:.7f}) '+condition
def get(query):
    import hashlib
    name=dest/(hashlib.sha256(query.encode()).hexdigest()[:20]+'.csv.gz')
    if not name.exists():
        t=time.monotonic()
        raw=nsc(query,timeout=360)
        if not raw.lower().startswith(b'quick_object_id,ra,dec,mjd_obs') or not raw.endswith(b'\n') or b'ERROR' in raw or raw.count(b'\n')>=140000:raise ValueError(raw[:240])
        print('rows',raw.count(b'\n')-1,'seconds',round(time.monotonic()-t,1),flush=True)
        write(name,raw)
    return pd.read_csv(name)
def test():
    a=get(sql(315.04,-17.85,.017))
    print(a.iloc[0,:16],flush=True)
    print('times',a.mjd_obs.agg(['min','max','nunique']).to_list(),flush=True)
    print(a[a.mjd_obs.between(56398.,56402.)].head(5).iloc[:,:16].to_string(index=False))
if __name__=='__main__':test()
