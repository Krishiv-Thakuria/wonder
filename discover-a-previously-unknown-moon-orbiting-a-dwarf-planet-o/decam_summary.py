"""Ranges of single-frame empirical tail counts for DECam."""
import sys,numpy as np
def report(path):
    a=np.loadtxt([s for s in open(path) if s.startswith('test ')],usecols=range(1,12))
    for k in np.unique(a[:,0]):
        for q in [.06,.09]:
            m=a[(a[:,0]==k)&(a[:,2]==q)]
            u=m[m[:,4]==500]
            for label,b in [('all',m),('500',u)]:
                print(int(k),q,label,'rows',len(b),'sep',np.round(np.percentile(np.linalg.norm(b[:,5:7],axis=1),[0,100]),3),'coef',np.round(np.percentile(b[:,7],[0,100]),4),'null sd',np.round(np.percentile(b[:,8],[0,100]),4),'tail count',int(min(b[:,9])),int(max(b[:,9])),'of',int(min(b[:,10])))
if __name__=='__main__':report(sys.argv[1])
