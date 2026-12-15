"""Test the earlier Subaru and Rubin arcs against newly assigned designations."""
from daily_rubin import newrows,sources,folder
from daily_next import root,ROOT,DATA,Catalog
from rubin_within_prior import original,cols,state,Fit
from sky import AS,norm,vec,tdb
from pathlib import Path
import time,hashlib,numpy as np,pandas as pd,argparse
def changes():
    a=Catalog(folder)
    b=Catalog(root)
    names=np.flatnonzero(~np.isin(b.name,a.name))
    print('catalog sizes',len(a.name),len(b.name),'new',len(names),flush=True)
    for w in [folder,root]:
        print(w.name,hashlib.sha256((w/'Distant.txt').read_bytes()).hexdigest(),flush=True)
    return b,names
def cross():
    cat,indices=changes()
    _,groups=newrows()
    from sky import dtype
    a=np.concatenate(list(groups.values()))
    d=pd.DataFrame({k:a[k] for k in ('ra','dec','mjd','mag')})
    d['name']=np.char.decode(a['name'],'ascii')
    d['code']=np.char.decode(a['code'],'ascii')
    b=sources()
    b=b[b.mjd.between(61000.,61200.)]
    for k in indices:
        name=cat.name[k]
        part=Fit(d.mjd,d.code,d.ra,d.dec,.2,epoch=cat.t[k])
        z=state(cat,k)
        dist=AS*norm(part.evaluate(z,part.t,part.obs)[0]-part.v)
        sub=d.assign(sep=dist)
        print(name,'Subaru',sub.loc[sub.sep.idxmin(),'name'],round(dist.min(),3),'near',sum(dist<2.),flush=True)
        if not name.startswith('2026 D'):continue
        x=Fit(b.mjd,'X05',b.ra,b.dec,.2,epoch=cat.t[k])
        diff=AS*norm(x.evaluate(z,x.t,x.obs)[0]-x.v)
        print('Rubin',len(b),sum(diff<2.),diff.min(),flush=True)
        if sum(diff<2.) or sum(dist<2.):
            t=pd.concat([sub[sub.sep<2.],b.assign(sep=diff,code='X05')[diff<2.]],ignore_index=True)
            t.to_csv(root/(name.replace(' ','_')+'-check.csv'),index=False)
def get():
    cat,idx=changes()
    errors=0
    for k in idx:
        if (ROOT/'halt').exists() or (root/'stop').exists():break
        s=cat.name[k]
        f=root/(s.replace(' ','_')+'-old.csv')
        if f.exists():continue
        try:
            d=original(s)
            print(s,len(d),d.code.value_counts().to_dict(),d.mjd.min(),d.mjd.max(),flush=True)
            d.to_csv(f,index=False)
            errors=0
        except Exception as e:
            print('error',s,type(e).__name__,str(e)[:89],flush=True)
            errors+=1
            if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(30)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fetch',action='store_true')
    if p.parse_args().fetch:get()
    else:cross()
