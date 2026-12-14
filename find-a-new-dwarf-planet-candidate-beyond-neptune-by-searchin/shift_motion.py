"""Reject stationary-image coincidences that bypass inter-night peak matching."""
import argparse
import numpy as np,pandas as pd
from sky import norm
from blind_tracks import load,trackrows
from shift_check import sample,path,positions,layout,coords,fields,ROOT,circle

def peaks(key):
    a=load(key,True)
    from scipy.spatial import cKDTree
    trees=[cKDTree(d[['east','north']].values) for d in a]
    d=pd.read_csv(ROOT/key/'trails.csv')
    for j,r in d.iterrows():
        track=trackrows(r,a)
        p=np.asarray([[u.east,u.north] for u in track])
        # A slow body can appear at a similar location on adjacent frames.
        # Check both ends simultaneously. Also use the extra night(s).
        sep=np.array([tree.query(p)[0] for tree in trees])
        print(key,j,'profile',r.profile,'endpoint separation',round(norm(p[0]-p[2]),3),
              'both within 0.35',np.flatnonzero((sep[:,[0,2]]<.35).all(axis=1)).tolist(),
              'extra distances',np.round(sep[6:][:,[0,2]],3).tolist(),flush=True)

def diagnostic(key,d,sign,maps=None):
    if maps is None:maps=[np.load(path(key,e),mmap_mode='r') for e in fields[key][3]]
    t,w=coords(key)
    xy=positions(d,t,w,layout(key),sign)
    test=d.copy()
    for j in range(2):
        a,b=3*j,3*j+2
        # At a fixed location in one exposure, compare the predicted center
        # with the opposite endpoint. For a real mover both differences should
        # favor the moving model unless a background source intervenes.
        v=sample(maps[a],xy[:,[a,b]])
        u=sample(maps[b],xy[:,[a,b]])
        e=v[:,0]-v[:,1]
        f=u[:,1]-u[:,0]
        test['gain'+str(j)]=(e+f)/2
        test['min'+str(j)]=np.minimum(e,f)
        test['sep'+str(j)]=norm(xy[:,a]-xy[:,b])
    passed=np.ones(len(d),bool)
    for j in '01':
        passed&=(test['gain'+j]>1.25)&(test['min'+j]>-.25)
    test['moves']=passed
    if 'range' not in d:return test
    # Check a central maximum in the held-out exposures as well. Reject a
    # nearby strong peak displaced from the trial, or a source on a flat band.
    dt=d.copy()
    dt['rho']=dt['range']
    pred=positions(dt,t,w,layout(key),sign)
    hits=[]
    for i in range(6,len(t)):
        p=pred[:,i]
        core=sample(maps[i],p)
        ring=sample(maps[i],p[:,None]+.72*circle)
        test['ring'+str(i)]=core-np.median(ring,axis=1)
        hits.append((test[f'test{i-6}']>2)&(test['ring'+str(i)]>.23*core)&
                    (np.max(ring,axis=1)<core+.8))
    test['checks']=np.sum(hits,axis=0)
    return test

def run(key,sign):
    base=ROOT/key/('shift' if sign>0 else 'shift-null')
    d=pd.read_csv(base.with_suffix('.test.csv'))
    test=diagnostic(key,d,sign)
    test.to_csv(base.with_suffix('.motion.csv'),index=False)
    need=min(2,len(fields[key][3])-6)
    kept=test[test.moves&(test.checks>=need)]
    print(key,sign,'compact',len(d),'move',test.moves.sum(),
          'check shape',(test.checks>=need).sum(),'joint',len(kept),flush=True)
    if len(kept):
        cols=['ra','dec','low','high','total','flux0','flux1','gain0','gain1','checks','check']
        print(kept[cols].head(12).round(5).to_string(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',choices=list(fields))
    for key in p.parse_args().fields:
        peaks(key)
        for s in [1,-1]:run(key,s)
