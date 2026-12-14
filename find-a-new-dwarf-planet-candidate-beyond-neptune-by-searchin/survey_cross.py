"""Check each refitted reverse candidate against the other survey windows."""
import argparse,subprocess
import pandas as pd,numpy as np
from sky import DATA,dtype
from survey_back import survey_type,ROOT
from refit import makefit
from verify_visits import residual

blocks=['reverse','reverse2','reverse3']
out=ROOT/'cross'


def check(origin,target,binary):
    w=[]
    for path in sorted((ROOT/origin).glob('*-audit.csv')):
        tag=path.stem.removesuffix('-audit')
        for i in pd.read_csv(path).seed:w.append(f'{tag}-{i}')
    if not w:return
    name=origin+'-to-'+target
    src=out/(name+'.bin')
    tmp=out/(name+'.csv')
    with src.open('wb') as fp:
        for key in w:
            b=np.load(ROOT/origin/(key+'.npz'))
            np.r_[b['state'],b['epoch'],-1.,-1.,-1.].astype('f8').tofile(fp)
    subprocess.run([str(binary),str(ROOT/target/'survey.bin'),str(src),str(tmp),'9','both'],check=True)
    hits=pd.read_csv(tmp)
    m=np.memmap(ROOT/target/'obs.bin',dtype=survey_type,mode='r')
    result=[]
    for seed,rows in hits.groupby('seed'):
        key=w[seed]
        b=np.load(ROOT/origin/(key+'.npz'))
        x=np.r_[b['train'],b['additional'],b['extra']]
        y=m[rows.row.to_numpy(dtype=int)]
        y=y[abs(y['mjd'][:,None]-x['mjd']).min(axis=1)>.55]
        if not len(y):continue
        f=makefit(x,float(b['epoch']),b['state'])
        err=residual(f,y.astype(dtype))
        for r,h in zip(y,err):
            if h<3.:
                result.append(dict(key=key,id=r['name'].decode(),expnum=r['line'],mjd=r['mjd'],error=h))
    pd.DataFrame(result,columns=['key','id','expnum','mjd','error']).to_csv(out/(name+'-refit.csv'),index=False)
    print(name,'solutions',len(w),'within 3',len(result),'within 1',sum(r['error']<1 for r in result),flush=True)
    if result:print(pd.DataFrame(result).nsmallest(3,'error').to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('origins',nargs='*',default=blocks)
    a=p.parse_args()
    out.mkdir(exist_ok=True)
    binary=(out/'check').resolve()
    subprocess.run(['c++','-O3','-DSURVEY_WINDOW','-std=c++17','all_fourth.cpp','-o',str(binary)],check=True)
    for origin in a.origins:
        assert origin in blocks
        for target in blocks:
            if target!=origin:check(origin,target,binary)
