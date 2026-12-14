"""Measure reported dates and near misses from the Legacy single-frame service."""
from sky import DATA,AS,norm,vec
from legacy import request,frames,score
from astropy.time import Time
from second import link
from second_stack import mode
from third import solve,associated
import numpy as np,pandas as pd

def two():
    f,a=link()
    s=mode(f)
    f.state=f.state-1.12*s
    f.cov-=.9999*np.outer(s,s)
    # Augment the DECam epochs with the last reported GCT0247 night.
    t=[Time('2019-02-27T06:00:00').mjd]+list(a['mjd'])
    return f,np.array(t)
def three():
    a=associated()
    return solve(a),a['mjd'][a['code']==b'W84']

def run():
    for label,source in [('gct',two),('d54',three)]:
        f,t=source()
        rd,_,_=f.predict(t,'W84')
        # Use one cutout per night, at its mean position. A 240 pixel cutout
        # spans about 63 arcsec and avoids most edge losses.
        results=[]
        for night in np.unique(t.astype(int))[::-1]:
            visit=t.astype(int)==night
            pos=rd[visit].mean(0)
            tag=label+str(night)
            try:
                p=request(tag,*pos,size=240)
                raw=list(frames(p))
                print(tag,'frames',len(raw),flush=True)
                if not raw:continue
                ts=np.array([r['mjd_obs']+r['exptime']/172800. for r,_,_,_ in raw])
                predict,cov,_=f.predict(ts,'W84')
                for i,frame in enumerate(raw):
                    close=norm(vec(*pos)-vec(*predict[i]))*AS<25
                    fixed=score(frame,pos)
                    moving=score(frame,predict[i]) if close else None
                    out=moving if moving else fixed
                    if out is None:continue
                    results.append(dict(tag=tag,moving=moving is not None,
                                        sigma=np.sqrt(np.linalg.eigvalsh(cov[i]).max()),**out))
                    if moving:print('on path',tag,out['exp'],out['band'],round(out['mjd'],5),round(out['sn'],2),round(out['mag'],2),flush=True)
                if results:pd.DataFrame(results).to_csv(DATA/(label+'-legacy.csv'),index=False)
            except Exception as e:print(tag,'skipped',repr(e)[:200],flush=True)
if __name__=='__main__':run()
