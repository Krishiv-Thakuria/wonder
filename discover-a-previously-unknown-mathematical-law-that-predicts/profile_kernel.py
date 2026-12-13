"""Sensitivity of out-of-group prediction to space and time scaling, dev only."""
import argparse
import numpy as np
import pandas as pd
from design import LAGS, build, clip, unit, weights, dot

def local(d):
    u,c,b,z,m=[d[v].to_numpy() for v in ('u','c','b','z','crw')]
    return np.column_stack([u,u*m,u*z,u*c,u*b,u*z*c,u*m*c,u*z*m])

def field(r,scale,exponent=.5,radius=1,shape=1,lag_power=0):
    q=abs(r)/(scale[:,None]*radius*LAGS**exponent)
    return np.average(unit(r)/(1+q**shape),axis=1,weights=LAGS**lag_power)

def profile(d):
    groups=pd.factorize(d.cluster)[0]
    K=groups.max()+1
    w=weights(d)
    y=d.y.values
    X=local(d)
    r=d[[f'r{i}' for i in range(1,9)]].values
    scale=d.scale.to_numpy()
    indices=[np.flatnonzero(groups==g) for g in range(K)]
    def loo(x):
        grams=[]; rhs=[]
        for idx in indices:
            m=x[idx,:]
            grams.append((m.conj().T@(w[idx,None]*m)).real)
            rhs.append((m.conj().T@(w[idx]*y[idx])).real)
        G=sum(grams)+.0001*np.eye(x.shape[1])
        b=sum(rhs)
        model=np.linalg.solve(G,b)
        beta=np.array([np.linalg.solve(G-q,b-t) for q,t in zip(grams,rhs)])
        pred=clip((x*beta[groups]).sum(axis=1))
        loss=np.bincount(groups,weights=K*w*abs(pred-y)**2)
        return model,loss
    base,ref=loo(X)
    print(len(y),'origins,',len(indices),'clusters',flush=True)
    print('base',base.round(4),'MSE',ref.mean(),flush=True)
    def run(name,vec):
        m,loss=loo(np.column_stack([X,vec]))
        a=ref-loss
        print(f'{name:<19} {1000*a.mean():6.2f} ± {1000*a.std(ddof=1)/np.sqrt(K):5.2f}   {sum(a>0)}/{K}',m.round(3),flush=True)
    a=field(r,scale)
    run('plain',unit(r).mean(axis=1))
    run('sqrt',a)
    run('sqrt*m',np.column_stack([a,a*d.crw]))
    run('sqrt+8',unit(r)/(1+abs(r)/(scale[:,None]*np.sqrt(LAGS))))
    for lag in [8,32,128]:
        v=d[f'home{lag}'].values
        run('center'+str(lag),unit(v)/(1+abs(v)/(scale*np.sqrt(lag))))
    for lag in [2,4,8,16,32,64,128]:
        sel=LAGS>=lag
        run('min'+str(lag),(unit(r)/(1+abs(r)/(scale[:,None]*np.sqrt(LAGS))))[:,sel].mean(axis=1))
    for lag in [2,4,8,16,32,64,128,256]:
        sel=LAGS==lag
        run('single'+str(lag),(unit(r)/(1+abs(r)/(scale[:,None]*np.sqrt(LAGS))))[:,sel].mean(axis=1))
    for decay in [-1,-.5,-.25,.25,.5,1]:
        run('time'+str(decay),field(r,scale,lag_power=decay))
    for k in [1,2,3,5,7]:
        def vec(j):
            return np.mean([unit(d[f'd{l}_{j}'].values) for l in range(1,k+1)],axis=0)
        run('echo'+str(k),np.column_stack([a,vec(1)-vec(0)]))
        run('echoWide'+str(k),np.column_stack([a,vec(2)-vec(-1)]))
        run('echoBoth'+str(k),np.column_stack([a,vec(1)-vec(0),vec(2)-vec(-1)]))
    grid=[]
    for exponent in [-.25,0,.25,.5,.75,1,1.25]:
        for radius in [.0625,.125,.25,.5,1,2,4,8,16]:
            for shape in [.5,1,2,4]:
                m,loss=loo(np.column_stack([X,field(r,scale,exponent,radius,shape)]))
                gain=ref-loss
                grid.append(dict(exponent=exponent,radius=radius,shape=shape,coef=m[-1],n=K,
                                 wins=sum(gain>0),gain=gain.mean(),se=gain.std(ddof=1)/np.sqrt(K)))
    return pd.DataFrame(grid)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    p.add_argument('--output',default='data/profile.csv')
    ns=p.parse_args()
    g=profile(build('dev',partial=ns.partial,extra=True))
    g.to_csv(ns.output,index=False)
    print(g.nlargest(8,'gain').round(5).to_string(index=False))
