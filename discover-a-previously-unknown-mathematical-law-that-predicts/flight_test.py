"""Locked multiscale flight evaluation on non-Aquila files and pigeons."""
import argparse
import zipfile
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from fine_fetch import zen
from mixture import fine_tracks
from flight import DEV,develop,regress,observations,paths,OUT
from tracks import displacement

def train(archive):
    dev=develop(archive)
    return {name:regress(dev,['a','b','c'],name).tolist() for name in ('next','separate')}

def pigeon_paths():
    for tr,bird in fine_tracks('pigeons'):
        # Local Cartesian chart only for these short flights.
        xy=displacement(tr.xy[0],tr.xy)
        yield bird,tr.time,np.column_stack([xy.real,xy.imag])

def scores(rows,coefs):
    a,b,c,_,_,_,s,_,y,f=rows.T
    r=rows[:,:3]
    avg=(a+b+c)/3
    pred={'zero':0.,'repeat':a,'half':.5*a,'ar3':r@coefs['next'],'speed8':a*s/(s+8.)}
    err={k:np.sum((y-p)**2) for k,p in pred.items()}
    err.update(late_zero=np.sum(f**2), late_ar3=np.sum((f-r@coefs['separate'])**2),
               late_nonlinear=np.sum((f-.0833*a-.3986*avg*abs(avg))**2))
    return err

def test(stream,name,coefs):
    summary={}
    for idx,t,x in stream:
        for start in range(0,len(t),40000):
            for dt in (2.,4.,8.):
                if len(t)<8 or t[-1]-t[0]<6*dt:
                    continue
                obs=observations(t[start:start+40000],x[start:start+40000],dt)
                if obs is None:
                    continue
                acc=summary.setdefault((idx,dt),{'n':0})
                acc['n']+=len(obs)
                for key,v in scores(obs,coefs).items():
                    acc[key]=acc.get(key,0)+v
    result=[]
    for (idx,dt),totals in summary.items():
        n=totals['n']
        if n<100:
            continue
        result.append(dict(source=name,species=name.split('_Dataset')[0],animal=idx,seconds=dt,n=n,
                           **{key:value/n for key,value in totals.items() if key!='n'}))
    print(name,'retained records across scales',len(result),flush=True)
    return result

def report(df):
    labels=['zero','repeat','half','ar3','speed8','late_zero','late_ar3','late_nonlinear']
    a=df.groupby(['seconds','species','source'])[labels].mean().groupby(['seconds','species']).mean()
    a['n']=df.groupby(['seconds','species']).n.sum()
    a['ids']=df.groupby(['seconds','species']).size()
    a.to_csv(OUT/'turn_by_species.csv',float_format='%.10g')
    b=a.reset_index()
    print(b[b.seconds==4][['species','n','ids','ar3','speed8','late_ar3','late_nonlinear']].round(5).to_string(index=False))
    main=b[b.species!='Columba_livia']
    results=[]
    for dt,d in main.groupby('seconds'):
        for model,refs in [('speed8',['zero','repeat','half','ar3']),('late_nonlinear',['late_zero','late_ar3'])]:
            for ref in refs:
                delta=d[ref]-d[model]
                win=(delta>0).sum()
                reps=np.random.default_rng(47).choice(delta.to_numpy(),size=(20000,len(delta)),replace=True)
                lo,hi=np.quantile(reps.mean(axis=1),[.025,.975])
                results.append(dict(seconds=dt,model=model,reference=ref,species=len(d),origins=d.n.sum(),
                                    mse=d[model].mean(),baseline=d[ref].mean(),gain=delta.mean(),lo=lo,hi=hi,
                                    wins=win,sign_p=binomtest(win,len(d)).pvalue))
    pd.DataFrame(results).to_csv(OUT/'turn_summary.csv',index=False,float_format='%.10g')

if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    p=argparse.ArgumentParser()
    p.add_argument('--eagles-only',type=Path)
    args=p.parse_args()
    path=args.eagles_only or zen.file('soaring')
    if not args.eagles_only and zen.md5(path)!=zen.FILES['soaring'][2]:
        raise ValueError('Incorrect soaring release')
    with zipfile.ZipFile(path) as z:
        coefs=train(z)
        (OUT/'turn_coefficients.json').write_text(json.dumps(coefs,indent=2)+'\n')
        out=test(pigeon_paths(),'Columba_livia',coefs)
        if not args.eagles_only:
            for member in z.namelist():
                name=Path(member).stem
                if member.endswith('.csv') and name not in DEV:
                    out+=test(paths(z,member),name,coefs)
        df=pd.DataFrame(out)
        df.to_csv(OUT/'turn_scores.csv',index=False,float_format='%.10g')
        report(df)
