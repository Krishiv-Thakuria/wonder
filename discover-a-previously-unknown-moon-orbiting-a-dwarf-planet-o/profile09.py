"""Sensitivity of orbital compatibility to the Gemini astrometric tolerance."""
from historical import *
# Inputs are the unconstrained native-frame binary solutions.
fits=np.array([[.7721,-2.393,.1032],[.4854,-1.8597,.1281],[.1199,-1.6511,.1813]])
def compare(e):
    v=np.load('orbit'+str(e)+'.npz')['models']
    june=propagate(v,2455007.056,37.554084,312.66438,14.83988)
    aug=propagate(v,2455049.964,37.302509,311.80523,14.84627)
    offsets=fits[:,:2]*[-116.4,116.5]
    print('June measurements',offsets,'mean',np.mean(offsets,axis=0))
    err=np.linalg.norm(june-np.mean(offsets,axis=0),axis=1)
    a=np.linalg.norm(aug,axis=1)
    for radius in [25,50,75]:
        ok=err<radius
        print(e,radius,ok.sum(),'Aug <150',sum(ok&(a<150)),'Aug <100',sum(ok&(a<100)))
    # Conditional illustration only. August has no precise upper limit.
    j=np.argmin((err/50)**2+(v[:,0]/25)**2+np.sum(((v[:,5:7]*MAS/D1-[-24,-241])/20)**2,axis=1)+(a/150)**2)
    print('example',v[j],'June/Aug',june[j],aug[j])
if __name__=='__main__':
    for e in [0.,.4]:compare(e)
