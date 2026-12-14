"""Validate the mixed-cadence trial with a fully separate fourth epoch."""
from sky import DATA,AS,rows,vec,norm,stations,elements,unit
from tracks import load,group_rows
from fourth import load_seeds
from refit import makefit
import pandas as pd,numpy as np,time,csv
from bridge import keys
def verify(tag='sparse'):
    orbit,t=load_seeds(tag)
    raw=rows()
    src,ix=load()
    dest=DATA/tag
    e=pd.read_csv(dest/'extra.csv')
    keep=e[e.gap>140]
    print('three-season seeds',len(orbit),'extra',e.seed.nunique(),'remote',keep.seed.nunique(),
          'remote within 1 arcsec',keep[keep.sep<1].seed.nunique(),flush=True)
    out=dest/'validation.csv'
    done=set(pd.read_csv(out).seed) if out.exists() and out.stat().st_size>0 else set()
    with out.open('a') as file:
        writer=None
        for j,seed in enumerate(keep.groupby('seed').sep.min().sort_values().index):
            if seed in done:continue
            b=raw[keep[keep.seed==seed].row.values]
            if any(key not in stations() for key in b['code']):continue
            x=orbit.loc[seed]
            i=x[['i','j','k']].to_numpy(dtype=int)
            a=group_rows(src,ix,t.orig.values[i])
            state=x[keys].values.astype(float)
            result=dict(seed=seed,labels=' '.join(t.name.values[i]),other=' '.join(np.unique(b['name'].astype(str))).strip(),
                        n=len(a),n_test=len(b),H=x.H,training=np.nan,held=np.nan,pred_sigma=np.nan,
                        joint=np.nan,worst=np.nan,a=np.nan,q=np.nan,inc=np.nan,r=np.nan)
            try:
                f=makefit(a,x.epoch,state)
                result['training']=f.rms
                if f.rms<.7:
                    p,c,_=f.predict(b['mjd'],b['code'])
                    diff=norm(vec(*p.T)-vec(b['ra'],b['dec']))*AS
                    result.update(held=np.sqrt(np.mean(diff**2)),pred_sigma=np.sqrt(np.linalg.eigvalsh(c).max()))
                    if result['held']<50:
                        g=makefit(np.r_[a,b],x.epoch,f.state)
                        el=elements(g.state)
                        result.update(joint=g.rms,worst=norm(g.res).max(),**{k:el[k] for k in ['a','q','inc','r']})
            except (ValueError,RuntimeError,np.linalg.LinAlgError,FloatingPointError): pass
            if writer is None:
                writer=csv.DictWriter(file,fieldnames=list(result))
                if file.tell()==0:writer.writeheader()
            writer.writerow(result)
            file.flush()
            if j%25==0:print('processed',j,time.ctime(),flush=True)
    d=pd.read_csv(out)
    print('evaluated',len(d),'held-out',d.held.count(),'joint',d.joint.count())
    ok=d.query('joint<0.30 and a>0 and r>28')
    print('low joint',len(ok),'held-out <0.50',len(ok[ok.held<.5]))
    print(ok.nsmallest(10,'held').round(4).to_string(index=False))
if __name__=='__main__':verify()
