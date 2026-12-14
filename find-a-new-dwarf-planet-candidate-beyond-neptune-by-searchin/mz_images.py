"""Test a short designated arc against DECam images from independent seasons."""
from fink_search import output
from footprints import find,cadc,decam
from decam import retrieve
from sky import DATA
import pandas as pd
import time,requests,subprocess
d=output(9)
# NOIRLab InstCal identifiers, midpoint MJD UTC, exposure and band from
# the public archive. Rerun the wide footprint query with --search.
files=[
 ('c4d_250122_085611_ooi_r_v1.fits.fz','a462a10f4203359844a9c85d179edb84',60697.372555228554,35.,'r'),
 ('c4d_250122_085935_ooi_r_v1.fits.fz','8fda830c4c1fbdd0253a0b4b9924fb04',60697.37491832477,35.,'r'),
 ('c4d_230414_081846_ooi_i_v1.fits.fz','70889952343385d1b5f71ae1d7b78168',60048.34689079583,90.,'i')]
def solution():
    from orbit import Fit
    import numpy as np
    s=np.load(d/'2025_MZ351-joint.npz')
    f=Fit([61186.19585],'X05',[250.77956],[-15.01418],.15,
          epoch=float(s['epoch']),limits=(52000.,62200.))
    f.state,f.cov=s['state'],s['cov']
    return f

def subset():
    import numpy as np
    f=pd.DataFrame(files,columns=['id','md5sum','mjd','exposure','band'])
    pos,c,_=solution().predict(f.mjd.values,'W84')
    f['pred_ra'],f['pred_dec']=pos.T
    f['sigmax']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    return f
def download():
    for r in subset().itertuples():
        if (d/(r.id+'.target.fits')).exists() or (d/(r.id+'.target.miss')).exists():continue
        if int(subprocess.check_output(['du','-sk',DATA]).split()[0])>16_500_000:break
        try:retrieve(r,timeout=180,folder=d)
        except requests.HTTPError as e:
            print('archive error',e.response.status_code,flush=True)
            if e.response.status_code in (403,429):break
        except (ValueError,requests.RequestException) as e:
            print('unavailable',r.id,str(e)[:80],flush=True)
            break
        time.sleep(15)
if __name__=='__main__':
    import sys
    if '--search' in sys.argv:
        if not (DATA/'cadc.csv').exists(): cadc()
        if not (DATA/'decam.json').exists(): decam()
        find(d/'2025_MZ351-joint.npz',d)
    download()
