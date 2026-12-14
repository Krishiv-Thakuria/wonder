"""Check Fink orbital grids against all observations from an older visit."""
import numpy as np,pandas as pd
import argparse,json
from fink_ranging import ROOT,rows,lookup,keys,Rapid,pack,norm,elements,stations
from refit import makefit
from verify_visits import residual

def groups(data,keys):
    sort=np.argsort(data['name'],kind='stable')
    names=data['name'][sort]
    out={}
    for k in np.unique(keys):
        base=data[k]
        name=base['name']
        ids=sort[names.searchsorted(name):names.searchsorted(name,side='right')]
        use=(data['code'][ids]==base['code'])&(abs(data['mjd'][ids]-base['mjd'])<90.)
        out[k]=ids[use]
    return out

def fit(dest):
    src=pd.read_csv(dest/'table.csv')
    raw=rows()
    a=np.load(dest/'arcs.npy')
    d=pd.read_csv(dest/'coarse.csv').sort_values('sep')
    if not len(d):return
    old=groups(raw,d.row.to_numpy())
    unique=np.unique(np.concatenate(list(old.values())))
    fields=np.concatenate([a.ravel(),raw[unique]])
    x,w=pack(fields)
    fast=Rapid(tag='history')
    attempts=set()
    found=[]
    count=0
    for r in d.itertuples():
        b=old[r.row]
        signature=(r.arc,tuple(b))
        if signature in attempts:continue
        attempts.add(signature)
        ids=np.r_[r.arc*3+np.arange(3),np.searchsorted(unique,b)+a.size]
        st=np.array([getattr(r,col) for col in keys])
        epoch=src.epoch.iat[r.arc]
        try:
            st,e=fast.fit(st,epoch,x[ids],len(ids),w[ids])
            count+=1
            rms=np.sqrt(np.mean(e**2))
            if rms>.3 or e.max()>1.:continue
            els=elements(st)
            if els['a']<0 or els['r']<27:continue
            H=src.mag.iat[r.arc]-10*np.log10(els['r'])
            if H>8:continue
            found.append(dict(arc=r.arc,epoch=epoch,ref=r.row,site=raw[r.row]['code'].decode(),
                   label=raw[r.row]['name'].decode().strip(),older=len(b),gap=r.gap,H=H,
                   rms=rms,maxerr=e.max(),ids=json.dumps(b.tolist()),**els,**dict(zip(keys,st))))
        except (ValueError,np.linalg.LinAlgError,OverflowError):pass
    print('distinct visits',len(attempts),'integrated',count,'retained',len(found),flush=True)
    if not found:return
    s=pd.DataFrame(found)
    s.to_csv(dest/'linked.csv',index=False)
    print('sizes',s.older.value_counts().to_dict(),flush=True)
    z=np.column_stack([s[keys+['epoch']].values,raw[s.ref.values]['mjd'],
              a[s.arc.values,0]['mjd'],a[s.arc.values,-1]['mjd']])
    z.astype('f8').tofile(dest/'more.bin')
    q=lookup(dest,dest/'more.bin','other',12)
    print('other rows',len(q),'independent seasons',sum(q.gap>140),flush=True)
    out=[]
    for m in q[q.gap>140].itertuples():
        rec=s.iloc[m.seed]
        if raw[m.row]['code'] not in stations():continue
        b=np.array(json.loads(rec.ids))
        if np.min(abs(raw[m.row]['mjd']-np.r_[raw[b]['mjd'],a[rec.arc]['mjd']]))<=140:continue
        tr=np.r_[a[rec.arc],raw[b]]
        f=makefit(tr,rec.epoch,rec[keys].to_numpy(float))
        err=residual(f,raw[[m.row]])[0]
        print('holdout',m.seed,m.row,err,flush=True)
        out.append(dict(seed=m.seed,row=m.row,gap=m.gap,refined=err))
    if out:pd.DataFrame(out).to_csv(dest/'independent.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',nargs='?',default='range0_33')
    fit(ROOT/p.parse_args().folder)
