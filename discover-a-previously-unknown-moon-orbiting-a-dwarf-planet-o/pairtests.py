"""Hold each target out of the reference set, test splits and inject close pairs."""
from close import *
import sys
def norm(p):
    gain,q,u,v,*_=p
    if q>1:q,u,v=1/q,-u,-v
    return gain,q,u,v
def run(mode):
    cat=list(catalog())
    assert len(cat)==37
    rng=np.random.default_rng(18010)
    for name,f,scale,cd,pars in sorted(cat,key=lambda row:(row[0] not in ('2010VW11','2010MQ116','2015BZ518','2011WJ157'),row[0])):
        ref=psf([v for v in cat if v[0]!=name])
        if mode=='split':
            for subset in ([0,1,2,3],[0,2],[1,3],[0,1],[2,3],[0,3],[1,2],[0],[1],[2],[3]):
                out=norm(closefit(f[subset],scale[subset],ref))
                print('sample',name,''.join(map(str,subset)),*np.round(out,4),flush=True)
        elif name not in known:
            for r in [1.25,2,3,5]:
                for frac in [.02,.05,.1,.25]:
                    for trial in range(int(mode)):
                        ang=rng.uniform(0,2*np.pi)
                        dx,dy=r*np.cos(ang),r*np.sin(ang)
                        # Shift each primary core, preserving exposure-dependent PSF.
                        kernel=f*np.clip(7-dist,0,1)
                        sim=f+frac*ndi.shift(kernel,(0,dy,dx),order=3)
                        gain,q,u,v=norm(closefit(sim,scale,ref))
                        print('trial',name,r,frac,trial,*np.round([gain,q,u,v,np.hypot(u-dx,v-dy)],4),flush=True)
if __name__=='__main__':run(sys.argv[1])
