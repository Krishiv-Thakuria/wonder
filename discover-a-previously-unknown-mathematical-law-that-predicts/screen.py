"""Restricted exploratory screen using leave-one-cluster-out validation."""
import argparse
import numpy as np
import pandas as pd
from design import LAGS,build,weights,dot,unit,clip

def screen(d,extra=True):
    groups=pd.factorize(d.cluster)[0]
    k=groups.max()+1
    wt=weights(d)
    y=d.y.values
    print('Development',len(d),'forecasts from',d.study.nunique(),'tables in',k,'clusters')
    u,v,w=d.u.values,d.v.values,d.w.values
    c,b,z,zp,m=[d[col].values for col in ('c','b','z','zp','crw')]
    cols=dict(u=u,m=m*u,z=z*u,c=c*u,b=b*u,zc=z*c*u,v=v,w=w,zp=zp*u,
              mc=u*m*c,mz=u*m*z,c2=u*c**2,z2=u*z**2,cv=c*v,zv=z*v)
    sm='u m z c b zc'.split()
    big=list(cols)
    r=d[[f'r{i}' for i in range(1,9)]].values
    a=unit(r)
    s=d.scale.values
    f=abs(r)/(np.sqrt(LAGS)*s[:,None])
    for j in range(8):
        cols['a'+str(j+1)]=a[:,j]
    cols['A']=a.mean(axis=1)
    for j in [2,3,4,5,6,7]:
        cols[f'first{j}']=a[:,:j].mean(axis=1)
    for q in [-1,-.5,-.25,.25,.5,1]:
        cols[f'exp{q}']=np.average(a,axis=1,weights=LAGS**q)
    cols['low']=(a/(1+f)).mean(axis=1)
    cols['high']=(a*f/(1+f)).mean(axis=1)
    cols['zA']=z*cols['A']
    cols['cA']=c*cols['A']
    cols['mA']=m*cols['A']
    cols['qA']=abs(cols['A'])*cols['A']
    cols['qU']=abs(cols['A'])*u
    cols['AzU']=dot(cols['A'],u)*u
    cols['vA']=dot(cols['A'],v)*u
    cols['H']=unit(d.home.values)
    for lag in (8,32,128):
        cols[f'H{lag}']=unit(d[f'home{lag}'].values)
    if extra:
        mids=unit(d[[f'm{j}' for j in range(1,8)]].values)
        cols['M']=mids.mean(axis=1)
        cols['AM']=(cols['M']+cols['A'])/2
        def avg(j,days=7):
            return np.mean([unit(d[f'd{k}_{j}'].values) for k in range(1,days+1)],axis=0)
        for off in range(-3,4):
            cols[f'D{off}']=avg(off)
        cols['E']=avg(1)-avg(0)
        cols['E2']=avg(2)-avg(-1)
        cols['E3']=avg(3)-avg(-2)
        cols['F']=(avg(1)+avg(2)-avg(-1)-avg(0))/2
        cols['D']=avg(1,1)-avg(0,1)
    X=np.column_stack(list(cols.values()))
    names=list(cols)
    grams=[];rhs=[]; ix=[]
    for g in range(k):
        j=np.nonzero(groups==g)[0]
        ix.append(j)
        x=X[j,:]
        grams.append((x.conj().T@(wt[j,None]*x)).real)
        rhs.append((x.conj().T@(wt[j]*y[j])).real)
    grams=np.asarray(grams);rhs=np.asarray(rhs)
    def score(spec,show=False):
        j=[names.index(c) for c in spec]
        a=grams[:,j,:][:,:,j]
        h=rhs[:,j]
        G=a.sum(axis=0)+.0001*np.eye(len(j))
        b=h.sum(axis=0)
        pred=np.zeros_like(y)
        for g,l in enumerate(ix):
            beta=np.linalg.solve(G-a[g],b-h[g])
            pred[l]=clip(X[np.ix_(l,j)]@beta)
        loss=abs(y-pred)**2
        if show:
            print({c:round(float(val),3) for c,val in zip(spec,np.linalg.solve(G,b))})
        return np.bincount(groups,weights=k*wt*loss)
    def compare(base,add):
        ref=score(base,True)
        print('MSE',round(float(ref.mean()),6),'improvements x1000:')
        for q in add:
            gain=(ref-score(base+q.split()))*1000
            print(f' {q:<23} {gain.mean():7.2f} ± {gain.std(ddof=1)/np.sqrt(k):5.2f}   {sum(gain>0)}/{k}')
    compare(sm,['v w zp','A','H','H8','H32','H128','H8 H32 H128','a1 a2 a3 a4 a5 a6 a7 a8','low','high','low high']+
            [n for n in cols if n.startswith(('first','exp'))])
    compare(sm+['A'],['v w zp','a1 a2 a3 a4 a5 a6 a7','zA','cA','mA','qA','qU','AzU','vA','low','H','H8 H32 H128']+
            (['M','D','D1','E','E2','E3','F','E E2 E3','D1 D0 D2 D-1'] if extra else []))
    compare(big+['A'],['low','mA','zA','AzU','H8 H32 H128']+(['F','E','D1 D0 D2 D-1'] if extra else []))
    score(sm+'a1 a2 a3 a4 a5 a6 a7 a8'.split(),True)
    if extra:
        score(sm+'A D1 D0 D2 D-1'.split(),True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    p.add_argument('--gap',type=int,default=0)
    p.add_argument('--stride',type=int,default=1)
    ns=p.parse_args()
    screen(build('dev',partial=ns.partial,extra=True,gap=ns.gap,stride=ns.stride))
