"""Enumerate all time permutations and measure track recovery on injected data."""
from quaoar import *
def scramble(s,t,cd,lo,hi):
    a,p,xy=grid(t,cd,lo,hi)
    # Keep each matrix paired with its image by swapping time labels.
    values=[]
    for j,order in enumerate(permutations(range(len(t)))):
        # Same first time reference even if the first visit was moved.
        uv=np.einsum('vij,nvj->nvi',np.linalg.inv(cd)@cd[list(order)],xy[:,order])
        idx,val=classify(s,uv)
        if j==0:
            print('observed',lo,hi,len(a),a[idx],p[idx],val,np.round(samples(s,uv[idx:idx+1]),2),flush=True)
        values.append(val)
        if j%100==99:print('orders',j+1,flush=True)
    print('tail',sum(v>=values[0]-1e-9 for v in values),len(values),'quantiles',np.quantile(values,[.5,.95,.99,1]),flush=True)
def inject(f,xy,dm):
    out=f.copy()
    for v,offset in enumerate(xy):
        for i in range(4):
            kernel=np.maximum(f[v,i],0)*np.clip(5-R,0,1)
            out[v,i]+=ndi.shift(kernel,offset[::-1],order=1)*10**(-dm*.4)
    return out
def test(f,t,cd,n,lo,hi):
    a,p,xy=grid(t,cd,lo,hi)
    rng=np.random.default_rng(20261215)
    for j in range(n):
        b=rng.uniform(lo,hi)
        q=rng.uniform(0,2*np.pi)
        truth=predict(np.asarray(b),np.asarray(q),t,cd)
        for dm in [5,6,7,8,9]:
            s=reduce(inject(f,truth,dm))
            k,peak=classify(s,xy)
            rms=np.sqrt(np.sum((xy[k]-truth)**2)/len(t))
            print('trial',j,round(b,2),dm,round(peak,3),round(rms,3),flush=True)
if __name__=='__main__':
    f,cd,t=readq()
    lo,hi=map(int,sys.argv[2:4])
    if sys.argv[1]=='null':scramble(reduce(f),t,cd,lo,hi)
    else:test(f,t,cd,int(sys.argv[1]),lo,hi)
