"""Find DECam visits outside the declination and latitude cuts of survey_fields."""
from survey_api import ROOT,write,nsc
from survey_fields import exposures
import numpy as np,pandas as pd
from sky import AS,vec,norm
from scipy.spatial import cKDTree
base=ROOT/'outer'
def more():
    path=base/'camera.csv.gz'
    if not path.exists():
        sql="""select ra,dec,mjd,glat,elat,expnum,exptime,nmeas,fwhm,depth95,depth10sig,exposure,filter
        from nsc_dr2.exposure where instrument='c4d' and (dec >= 5 or abs(elat)>=40)
        and exptime >= 25 and filter in ('r','i','g','z','VR')"""
        raw=nsc(' '.join(sql.split()),timeout=380)
        if not raw.startswith(b'ra,dec,mjd') or not raw.endswith(b'\n'):raise ValueError(raw[:100])
        write(path,raw)
    return pd.read_csv(path)

def all_visits():
    return pd.concat([more(),exposures()]).sort_values('mjd').reset_index(drop=True)

if __name__=='__main__':
    d=more()
    print('north',sum(d.dec>=5),'higher latitude',sum(abs(d.elat)>=40))
    print(d.describe().T.round(2))
