"""Inspect two-season Rubin / isolated-file associations for persistent light."""
import numpy as np,pandas as pd
import time,argparse,json
from fink_history import ROOT,rows,keys,makefit,residual
from sky import lonlat,norm,AS,vec,elements
from survivor_refs import score
from fink_tests import images,stamps

def fit(base):
    s=pd.read_csv(base/'linked.csv')
    raw=rows()
    arcs=np.load(base/'arcs.npy')
    out=[]
    for r in s.itertuples():
        b=raw[np.array(json.loads(r.ids))]
        a=arcs[r.arc]
        data=np.r_[b,a]
        f=makefit(data,r.epoch,np.array([getattr(r,k) for k in keys]))
        miss=[]
        bound=True
        for v in a:
            keep=abs(data['mjd']-v['mjd'])>.4
            try:
                g=makefit(data[keep],r.epoch,f.state)
                bound&=elements(g.state)['a']>0
                miss.append(np.max(residual(g,data[~keep])))
            except (ValueError,np.linalg.LinAlgError,OverflowError):
                miss.append(np.inf)
                bound=False
        u=vec(b['ra'],b['dec'])
        rd=lonlat(u.mean(axis=0))
        rec=dict(row=r.Index,label=r.label,site=r.site,arc=r.arc,rms=f.rms,
                 heldmax=max(miss),bound=bound,H=r.H,q=r.q,inc=r.inc,
                 move=norm(u[0]-u[-1])*AS,ra=rd[0],dec=rd[1])
        try:
            rec.update(score('rangeref-'+str(b['line'][0]),rd))
            time.sleep(2)
        except Exception as e:
            print('reference unavailable',r.Index,type(e).__name__,flush=True)
            time.sleep(4)
        out.append(rec)
        pd.DataFrame(out).to_csv(base/'checks.csv',index=False)
        print(r.Index,r.label,'held',round(max(miss),3),'ref',round(rec.get('score',np.nan),3),flush=True)

def test(base,mode):
    d=pd.read_csv(base/'checks.csv')
    use=d[(d.bound)&(d.heldmax<1.)&(d.q>24)&(d.H<6.6)&(d.score.fillna(0)<4)].sort_values('heldmax')
    print('selected',len(use),flush=True)
    s=pd.read_csv(base/'linked.csv')
    t=pd.read_csv(base/'table.csv')
    raw=rows()
    arcs=np.load(base/'arcs.npy')
    for row in use.itertuples():
        j=row.row
        r=s.iloc[j]
        path=base/f'earlier-{j}'
        path.mkdir(exist_ok=True)
        print('target',j,row.label,flush=True)
        if mode=='stamps':
            g=t.iloc[r.arc]
            p=pd.read_csv(ROOT/g.cone/'alerts.csv').iloc[[g.i,g.j,g.k]]
            q=stamps(p.diaSourceId)
            q.to_csv(path/'stamps.csv',index=False)
            print(q.round(3).to_string(index=False),flush=True)
        if mode=='images':
            data=np.r_[raw[np.array(json.loads(r.ids))],arcs[r.arc]]
            f=makefit(data,r.epoch,r[keys].to_numpy(float))
            try:images(f,path,48)
            except Exception as e:print('image error',j,type(e).__name__,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',nargs='?',default='range0_33')
    p.add_argument('--mode',choices=['fit','stamps','images'],default='fit')
    a=p.parse_args()
    if a.mode=='fit':fit(ROOT/a.folder)
    else:test(ROOT/a.folder,a.mode)
