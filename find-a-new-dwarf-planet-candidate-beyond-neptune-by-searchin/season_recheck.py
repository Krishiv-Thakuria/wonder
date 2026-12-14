"""Direct image replay for the remaining small-perihelion hypotheses."""
import time,argparse
from season_images import request,frames,score,outdir,pd
from season_flux import recover
from survey_api import ROOT
from orbit import Fit
import numpy as np


def run(tag,nums,frozen=False):
    if frozen:
        d=pd.read_csv('measurements/'+tag+'-input.csv')
        z=d.iloc[0]
        f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=z.epoch,limits=(54500,61900))
        f.solve(z[['x','y','z','vx','vy','vz']].to_numpy(dtype=float))
        path=ROOT/'low-replay'
        (path/'support').mkdir(exist_ok=True,parents=True)
        w=pd.read_csv('measurements/'+tag+'-test.csv')
        w.to_csv(path/'support'/(tag+'-pred.csv'),index=False)
        nums=w.expnum.values
    else:
        from season_images import model
        path=outdir
        f,d=model(tag)
        w=pd.read_csv(outdir/'support'/(tag+'-pred.csv'))
    result=[]
    for n in nums:
        r=w[w.expnum==n].iloc[0]
        try:
            p=request('season-'+tag+'-'+str(n),r.ra,r.dec,size=144)
            a=next(frame for frame in frames(p) if frame[0]['expnum']==n)
            v=score(a,[r.ra,r.dec])
            if v:
                result.append(dict(target=True,expected=r.expected,pred_exp=n,sigma=r.sigma,**v))
                print(tag,n,v['sn'],flush=True)
        except Exception as e:
            print('unavailable',n,type(e).__name__,flush=True)
            time.sleep(8)
    if result:
        pd.DataFrame(result).to_csv(path/(tag+'-legacy.csv'),index=False)
        recover(tag,folder=path,fitted=(f,d))


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('tag',choices=['0099-387-51007','0060-1108-31341'])
    cli.add_argument('expnums',nargs='*',type=int)
    cli.add_argument('--frozen',action='store_true')
    a=cli.parse_args()
    run(a.tag,a.expnums,a.frozen)
