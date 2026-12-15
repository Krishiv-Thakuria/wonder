"""Stack independent dithers for Gonggong."""
from snapshot import register,dist,k
from search import *
def stacks(target='2007OR10',programs=('15207','15500')):
    out=[]
    for key,rs in group([target]).items():
        if rs[0]['proposal_id'] not in programs:continue
        p=register(rs)
        if p is None:
            print('outside',key);continue
        f,pars,cd=p
        keep=(pars[:,3]>1.05)&(pars[:,3]<2.25)&(np.linalg.norm(pars[:,:2]-np.median(pars[:,:2],axis=0),axis=1)<1.25)
        print(key[1],len(rs),keep.sum(),np.round(np.median(pars[:,:2],axis=0),2),flush=True)
        if keep.sum()<4:continue
        scale=np.sum(f[:,dist<4],axis=1)
        combined=np.median(f[keep]/scale[keep,None,None],axis=0)
        out.append((key[1],combined,cd,np.mean([r['t_min']+r['t_exptime']/172800 for r in rs])))
    return out
def field(st):
    labels,f,cd,t=zip(*st)
    z=np.stack([score(a-np.median(np.delete(f,i,axis=0),axis=0)) for i,a in enumerate(f)])
    for key,s,mat in zip(labels,z,cd):
        for v,u,w in peaks(s,4,54)[:2]:
            print(key,round(float(v),2),int(u),int(w),np.round(mat@[u,w],3))
    return z,np.array(cd),np.array(t)
if __name__=='__main__':field(stacks())
