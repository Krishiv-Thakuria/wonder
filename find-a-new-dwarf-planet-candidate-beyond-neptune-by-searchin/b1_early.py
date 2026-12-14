"""Test predictions in earlier DECam images, keeping all eligible exposures."""
from legacy import request,frames,score
from b1_full import folder
from survey_api import ROOT
import pandas as pd,numpy as np
import time,argparse


def run(limit):
    d=pd.read_csv(folder/'earlyvisits.csv').head(limit)
    out=[]
    for r in d.itertuples():
        if (ROOT/'halt').exists():break
        try:
            path=request('b1-'+str(r.expnum),r.pred_ra,r.pred_dec,size=160)
            matched=False
            rd=[r.pred_ra,r.pred_dec]
            for frame in frames(path):
                a=score(frame,rd)
                if a is None:continue
                target=a['exp']==r.expnum
                if target:
                    if abs(a['mjd']-r.mid)>.0002:raise ValueError('wrong epoch')
                    matched=True
                    print(r.expnum,r.filter,'score',round(a['sn'],3),'mag',round(a['mag'],3),
                          'depth',round(a['cal']-2.5*np.log10(5*a['err']),3),
                          'sigma',round(r.sigma,3),flush=True)
                out.append(dict(pred_exp=r.expnum,target=target,sigma=r.sigma,**a))
            if not matched:print(r.expnum,'missing',flush=True)
            if out:pd.DataFrame(out).to_csv(folder/'earlyphot.csv',index=False)
        except Exception as e:
            print(r.expnum,'failed',str(e)[:120],flush=True)
            time.sleep(12)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=21)
    run(p.parse_args().limit)
