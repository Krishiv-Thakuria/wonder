"""Optional compiled independent propagation for large model searches."""
from flyby import *
from ctypes import CDLL,c_double,c_int
from pathlib import Path
lib=CDLL(str(Path('data/tides.so').resolve()))
lib.integrate.argtypes=[np.ctypeslib.ndpointer(dtype=np.float64,shape=(12,),flags='C_CONTIGUOUS'),c_double,c_double,c_double]
lib.integrate.restype=c_int
def fast(x,gm,t,m,d,offset=(-24.458,-240.506)):
    z=x[0]*1e6
    state=np.r_[primary,np.array(offset)*(D1+z)/MAS,z,x[1:]*.001].astype(float)
    if lib.integrate(state,gm,t,2e-10):raise ValueError('collision or integration problem')
    r=m@state[6:9]
    return r[:2]*MAS/(d+r[2])
if __name__=='__main__':
    from september import *
    a=np.loadtxt(sys.argv[1]);a=a[(a[:,8]<.1)&(a[:,9]>0)]
    for dt,m,d in [(tj,jmat,dj),(augt,augm,augd),(delta,mat,dist),(DT,rot,D2)]:
        errors=[]
        for row in a[::17]:
            args=(row[4:8],row[3],dt,m,d)
            errors.append(norm(simulate(*args,offset=row[12:14])-fast(*args,offset=row[12:14])))
        print('positions',len(errors),'maximum difference mas',max(errors),flush=True)
        assert max(errors)<.05
