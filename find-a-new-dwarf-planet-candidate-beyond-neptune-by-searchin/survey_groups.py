"""Retrieve isolated and merged short-duration object centroids for DEEP B1."""
from survey_api import ROOT,write,nsc
from survey_fields import exposures
import pandas as pd,numpy as np,time,argparse
from sky import vec,norm,AS

folder=ROOT/'groups'
tiles=[(352.5,-4.,.86),(351.65,-5.04,.86),(353.9,-4.04,.86),(353.4,-5.50,.86),
       (351.55,-3.65,.80),(352.82,-2.80,.77),(350.6,-5.25,.76)]


def get(i,field):
    folder.mkdir(exist_ok=True,parents=True)
    target=folder/f'{i}.csv.gz'
    if target.exists():return
    a,b,r=field
    # Include singleton points below the original S/N threshold as well as
    # the merged centroids. Restrict to the six-night campaign in advance.
    sql=f"""select id,ra,dec,mjd,raerr,decerr,ndet,nphot,deltamjd,vrmag,vrerr,
        asemi,bsemi,fwhm,class_star,flags from nsc_dr2.object where
        q3c_radial_query(ra,dec,{a:.6f},{b:.6f},{r:.6f}) and
        (mjd between 58723 and 58726 or mjd between 58753 and 58756)
        and deltamjd < 0.27 and nphot>=1 and flags<=3
        and vrmag between 15.5 and 24.9 and vrerr between 0.001 and 0.27"""
    t=time.time()
    data=nsc(' '.join(sql.split()),timeout=350)
    if not data.startswith(b'id,ra,dec,') or not data.endswith(b'\n') or b'ERROR' in data:
        raise ValueError('bad table')
    print(i,'rows',data.count(b'\n')-1,'seconds',round(time.time()-t,1),flush=True)
    write(target,data)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--stop',type=int,default=len(tiles))
    args=cli.parse_args()
    for i,c in enumerate(tiles[:args.stop]):
        if (ROOT/'halt').exists():break
        try:get(i,c)
        except Exception as err:
            print('failed',i,str(err)[:130],flush=True)
            break
        time.sleep(20)
