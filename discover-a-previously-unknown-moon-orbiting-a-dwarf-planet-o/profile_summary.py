"""Summarize the reference-by-reference CFHT center and phase trials."""
import sys,numpy as np
def report(path):
    a=np.loadtxt([s for s in open(path) if s.startswith('case ')],usecols=range(1,10))
    for m in np.unique(a[:,1]):
        for q in [.06,.09]:
            z=a[(a[:,1]==m)&(a[:,3]==q)]
            if not len(z):continue
            print(m,q,'cases',len(z),'max counts',int(max(z[:,7])),'of',int(z[0,8]),'at least 5%',sum(z[:,7]>=.05*z[:,8]),'observed loss difference range',min(z[:,5]),max(z[:,5]))
if __name__=='__main__':report(sys.argv[1])
