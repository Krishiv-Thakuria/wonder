from exterior import *
def orders(n,count,seed):
    rng=np.random.default_rng(seed)
    out=[tuple(range(n))]
    while len(out)<count:
        v=tuple(rng.permutation(n))
        if v not in out:out.append(v)
    return out
if __name__=='__main__':
    st=stacks('MAKEMAKE')
    s,cd,t=field(st)
    assert len(t)==11
    sweep(int(sys.argv[1]),s,cd,t,orders(11,1024,136472),(.72,2.10,32000),(180.,52.,34000.,85000.))
    # The following coordinates are the leading normalized Sobol vector for n=28.
    if int(sys.argv[1])==28:
        hold=stacks('MAKEMAKE',('18006',))
        assert len(hold)==4
        z,m,d=field(hold)
        u=np.array([[.92234188,.25637755,.8765195,.81179667,.3798038,.68021779]])
        sky=paths(u,np.r_[t[0],d],180.,52.,34000.,85000.)[0][0,1:]
        for v,mat,a in zip(sky,m,z):
            x,y=np.linalg.solve(mat,v)
            print('holdout',v,x,y,ndi.map_coordinates(a,[[k+y],[k+x]],order=1)[0])
