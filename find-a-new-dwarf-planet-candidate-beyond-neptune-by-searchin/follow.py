"""Search further dates with the frozen four-centroid update.
Retain all eligible records. The two earlier paths are off limits for scoring.
"""
from sky import DATA,AS,vec,norm
from legacy import frames,request,score
from sweep import listing,setup
from refine import centroid
import numpy as np,pandas as pd
from astropy.time import Time

def orbit():
    f,_=setup('gct')
    saved=np.load(DATA/'gct-refined.npz')
    f.state=saved['state']
    f.cov=saved['cov']
    return f

def dates():
    f=orbit()
    # First listed MJD on each of the 16 nights returned by sweep.py.
    initial=np.array([
        58468.306726407405,58467.29415013889,58599.99477835185,57762.317719481485,
        56733.1746961574,57398.349163046296,57522.02663181481,59277.12094283333,
        57403.312089481486,58518.27955205555,57839.11430626852,57109.112477787035,
        57814.184250481485,57843.13325980556,57110.00285062963,58256.10305713889,
    ])
    covered=pd.read_csv(DATA/'hits-gct.csv')
    _,used=setup('gct')
    t=np.r_[initial,used,Time('2019-02-27T06:00:00').mjd]
    inside=np.unique(t.astype(int),return_index=True)[1]
    times=t[inside]
    pos,_,_=f.predict(times,'W84')
    records=[]
    for mjd,p in zip(times,pos):
        try:
            q=list(listing(*p))
            records.extend(q)
            print('mjd',int(mjd),'returned',len(q),'at epoch',[e['exp'] for e in q if abs(e['mjd']-mjd)<.5],flush=True)
        except Exception as e:print('listing',mjd,repr(e)[:85])
    d=pd.DataFrame(records)
    rd,cov,_=f.predict(d.mjd.values,'W84')
    d['pred_ra'],d['pred_dec']=rd.T
    d['sep']=norm(vec(*rd.T)-vec(d.ra.values,d.dec.values))*AS/3600
    d['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    d=d.sort_values('sep').drop_duplicates('exp')
    test=d[(d.sep<.48)&(d.exptime>=30)&~d.exp.isin(covered.exp)]
    test.to_csv(DATA/'verification.csv',index=False)
    print('extra',len(test),flush=True)
    return test

def replay(f):
    # Replay the 14 precise detector queries and two usable cutout queries.
    # Midpoints from the original listings. Measurements use the FITS times.
    table=[
        (425284,"N6","z",57109.11247778704,217,0),
        (292420,"S27","g",56733.17469615740,173,0),
        (510295,"S24","z",57398.34916304630,89,0),
        (819550,"N16","g",58518.27955205555,150,0),
        (541774,"N10","g",57522.02663181481,76,0),
        (850333,"S11","z",58599.99477835185,50,0),
        (607968,"S10","r",57762.31771948149,40,0),
        (970982,"N23","i",59277.12094283333,90,7.951386704e-16),
        (607969,"S10","g",57762.31868987963,71,8.414876913e-06),
        (541775,"N10","r",57522.02809544445,120,8.811171918e-06),
        (970983,"S29","i",59277.12231383333,90,2.575709118e-05),
        (425593,"S5","z",57109.99658984259,151,0.0001066679525),
        (850311,"S11","r",58599.96973361111,30,0.0003028172696),
        (828155,"N9","i",58541.28300583333,90,0.0006117676882),
        (414207,"N12","r",57078.33399061111,30,0.2218983782),
        (420131,"S6","g",57091.14869761110,30,0.3072710288),
    ]
    d=pd.DataFrame(table,columns=['exp','chip','band','mjd','exptime','sep'])
    co,_,_=f.predict(d.mjd.values,'W84')
    d['pred_ra'],d['pred_dec']=co.T
    d.to_csv(DATA/'verification.csv',index=False)
    return d[d.sep>=.001]

def run(frozen=False):
    f=orbit()
    d=replay(f) if frozen else dates()
    results=[]
    previous=set(pd.read_csv(DATA/'hits-gct.csv').exp)
    seen=set()
    for r in d.itertuples():
        if int(r.mjd) in seen:continue
        seen.add(int(r.mjd))
        try:
            tag='verify_'+str(r.exp)
            p=request(tag,r.pred_ra,r.pred_dec,size=100)
            raw=list(frames(p))
            if not raw:continue
            t=np.array([z['mjd_obs']+z['exptime']/172800. for z,_,_,_ in raw])
            co,cov,_=f.predict(t,'W84')
            close=norm(vec(*co.T)-vec(r.pred_ra,r.pred_dec))*AS
            for j in np.flatnonzero((close<10)&(abs(t-r.mjd)<.45)):
                if raw[j][0]['expnum'] in previous:continue
                out=score(raw[j],co[j])
                if out is None:continue
                q=centroid(raw[j],co[j])
                ref=[score(frame,co[j]) for k,frame in enumerate(raw) if abs(t[k]-t[j])>1.]
                control=[a['sn'] for a in ref if a]
                med=np.median(control) if len(control)>2 else np.nan
                rec=dict(tag=tag,pred_ra=co[j,0],pred_dec=co[j,1],sigmax=np.sqrt(np.linalg.eigvalsh(cov[j]).max()),
                         control=med,**out)
                if q:rec.update({'fit_'+key:val for key,val in q.items()})
                results.append(rec)
                print('test',out['exp'],out['mjd'],out['band'],'S/N',round(out['sn'],2),'ref',round(med,2),flush=True)
            if results:pd.DataFrame(results).to_csv(DATA/'verification-images.csv',index=False)
        except Exception as e:print('unavailable',r.exp,repr(e)[:110],flush=True)
    print('verification done',len(seen),len(results))
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--replay',action='store_true')
    run(p.parse_args().replay)
