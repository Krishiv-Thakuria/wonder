"""Score the nine published trial 486 templates on later additions and the earlier time window."""
from k2_486 import *
regions={'C':cut,'D':cut,'E':cut,'F':cut}
def subsets():
    available=pd.read_csv(lead/'remaining.csv')['index']
    ix=sorted(int(n) for n in available if n!=1722)
    assert len(ix)==36
    earlier=pd.read_csv(lead/'earlier.csv')['index'].to_list()
    assert len(earlier)==36
    lookup=dict(C=ix[18:],D=ix[:18],E=earlier[:18],F=earlier[18:])
    assert not set(ix+earlier)&set(pd.concat([pd.read_csv(lead/(l+'.csv')) for l in 'AB'])['index'])
    return lookup
def inputs(letter):
    d=root if letter in 'CD' else early
    return [d/f'{k}.npz' for k in subsets()[letter]]

def assess(labels,save=False):
    a=read_maps(labels)
    z=pd.read_csv(lead/'paths.csv')
    paths=directions(a,z)
    s,n,signal,w=fixed(a,paths)
    offsets=np.mgrid[-8:9,-8:9].reshape(2,-1).T*2.0
    offsets=offsets[norm(offsets)>=4.5]
    xy=(paths[:,:,None]+offsets[None,None]).reshape(len(paths),-1,2)
    ctl,nc,_,_=fixed(a,xy)
    ctl=ctl.reshape(len(z),-1)
    nc=nc.reshape(len(z),-1)
    good=nc>=np.maximum(8,n[:,None]-2)
    assert np.isfinite(s).all()
    b=z[['rho','q','inc']].copy()
    b['score']=s;b['n']=n
    b['positive']=((signal>.45)&(w>.01)).sum(axis=0)
    b['above']=((ctl>=s[:,None])&good).sum(axis=1)
    b['controls']=good.sum(axis=1)
    # Compare the best across all nine distances to the best for each shift.
    accepted=good.all(axis=0)
    top=ctl[:,accepted].max(axis=0)
    print(labels,len(paths),'valid comparison paths',accepted.sum(),'as high across distances',sum(top>=s.max()),flush=True)
    print(b.round(3).to_string(index=False),flush=True)
    if save:b.to_csv(lead/(labels+'-scores.csv'),index=False)
    return b
def reserve(letter):
    paths=inputs(letter)
    assert all(p.is_file() for p in paths)
    keep_maps(paths,letter,7,rect=regions[letter])
    assess(letter,True)
def monitor(minutes=122):
    pending=set(subsets())
    deadline=time.monotonic()+60*minutes
    while pending and not stop() and time.monotonic()<deadline:
        for key in sorted(pending):
            if not all(f.is_file() for f in inputs(key)):continue
            if not (lead/(key+'-scores.csv')).exists():
                print('testing',key,time.ctime(),flush=True)
                reserve(key)
            pending.remove(key)
        if pending:time.sleep(42)
if __name__=='__main__':
    if '--collect' in sys.argv:monitor()
    else:
        for label in sys.argv[1:]:assess(label)
