"""Time-resolved residual imaging of Haumea in June 2010."""
from search import *
from quaoar import basis
from scipy.stats import qmc
import sys
K=54
Y,X=np.mgrid[-K:K+1,-K:K+1]
R=np.hypot(X,Y)
def prepare():
    rs=sorted((r for r in rows() if r['proposal_id']=='12243'),key=lambda r:r['t_min'])
    assert len(rs)==270
    f=[];t=[];cds=[]
    for r in rs:
        a,cd,pos,amp,w,res,e=locate(r)
        if amp<10000 or amp>55000 or np.linalg.norm(pos-e-[-2.2,.8])>1 or not 1.1<w<2.3:
            print('omit',r['obs_id'],amp,w,pos-e);continue
        s=ndi.map_coordinates(a,[pos[1]+Y,pos[0]+X],order=3)
        s-=np.median(s[R>40])
        f.append(s/s[R<5].sum())
        t.append(r['t_min']+r['t_exptime']/172800)
        cds.append(cd)
    indices=np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.012)+1)
    print('accepted',len(f),'groups',list(map(len,indices)))
    f=np.array(f)
    np.savez('frames2010.npz',f=f,t=t)
    v=np.array([np.median(f[i],axis=0) for i in indices])
    ts=np.array([np.mean(np.array(t)[i]) for i in indices])
    mat=np.array([np.mean(np.array(cds)[i],axis=0) for i in indices])
    np.savez('deep.npz',v=v,t=ts,cd=mat)
    return v,ts,mat
def residual(v):
    med=np.median(v,axis=0)
    return np.stack([score(np.where(R<4,0,a-med)) for a in v])
def diagnose(v,t,cd):
    for label,im in [('median',score(np.median(v,axis=0))),*enumerate(residual(v))]:
        print(label,[(round(float(a),1),int(b),int(c)) for a,b,c in peaks(im,5,49)[:5]])
if __name__=='__main__':diagnose(*prepare())
