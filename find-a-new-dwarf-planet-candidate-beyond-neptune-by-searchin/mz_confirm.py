"""Measure the held-out 2023 DECam image at the Lowell + Rubin prediction."""
from mz_images import d,subset
from fink_decams import three_model
from fink_three import datasets,solve,compare
from sky import DATA,dtype,norm,vec,AS
from decam_measure import measure
from survivor_refs import score
from legacy import request,frames,score as legacy_score
import numpy as np,pandas as pd

def measure_three():
    f=three_model(d,'2025_MZ351')
    out=[]
    for r in subset().itertuples():
        path=d/(r.id+'.target.fits')
        if not path.exists():continue
        xy,cov,_=f.predict([r.mjd],'W84')
        z=r._replace(pred_ra=xy[0,0],pred_dec=xy[0,1],sigmax=np.sqrt(np.linalg.eigvalsh(cov)[0,1]))
        m=measure(z,filename=path)
        out.append(m)
        print(z.id,'prediction',xy[0],'sigma',z.sigmax,'estimated',m['ra'],m['dec'],
              'controls >=',m['exceed'],m['controls'],flush=True)
        pd.DataFrame(out).to_csv(d/'conditional.csv',index=False)
    return pd.DataFrame(out)

def confirm(m):
    r=m[m.id.str.startswith('c4d_230414')].iloc[0]
    if r.sn<4 or r.offset>.5:
        print('no centered source',flush=True)
        return
    v=np.zeros(1,dtype=dtype)
    for k in ['ra','dec','mjd']:v[k]=r[k]
    v['code']=b'W84'
    v['band']=b'i'
    _,_,(lowell,old,new),st,epoch=next(x for x in datasets() if x[0]=='2025_MZ351')
    for name,train,test in [('DECam',np.r_[lowell,old,new],v),
                            ('Lowell',np.r_[v,old,new],lowell),
                            ('2026',np.r_[v,lowell,old],new),
                            ('2025',np.r_[v,lowell,new],old)]:
        g=solve(train,st,epoch)
        print('omit',name,compare(g,test),flush=True)
    a=np.r_[v,lowell,old,new]
    g=solve(a,st,epoch)
    print('all',len(a),'rms',g.rms,'max',norm(g.res).max(),flush=True)
    np.savez(d/'MZ351-W84.npz',epoch=epoch,state=g.state,cov=g.cov)
    try:print('deep reference',score('mz23-check',[r.ra,r.dec]),flush=True)
    except Exception as e:print('reference unavailable',type(e).__name__,flush=True)
    try:
        tgz=request('mz23-other',r.ra,r.dec,144)
        for frame in frames(tgz):
            info=legacy_score(frame,[r.ra,r.dec])
            if info:print('same sky',info['exp'],info['mjd'],info['band'],round(info['sn'],3),flush=True)
    except Exception as e:print('reference visits unavailable',type(e).__name__,flush=True)

if __name__=='__main__':confirm(measure_three())
