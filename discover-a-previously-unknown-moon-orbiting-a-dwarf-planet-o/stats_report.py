"""Summarize blind and forced injections."""
from collections import defaultdict
import sys,numpy as np
def gem(path):
    data={};sims=defaultdict(list)
    for line in open(path):
        a=line.split();key=tuple(a[1:3])
        if a[0]=='data':data[key]=float(a[3])
        elif a[0]=='sim':sims[key].append([float(t) for t in a[4:]])
    assert len(data)==10
    for key,m in sims.items():
        assert len(m)==1024
        a=np.array(m)
        false=sum(a[:,0]>=data[key])
        good=(np.linalg.norm(a[:,5:7]-[.8,-2.4],axis=1)<1)&(a[:,4]>np.quantile(a[:,0],.95))
        print(*key,data[key],false,sum(good),len(a))
def webb(path):
    data=defaultdict(list)
    for line in open(path):
        if line.startswith('trial '):
            a=line.split();data[a[1]].append([float(v) for v in a[3:]])
    assert len(data)==7
    for name,m in data.items():
        assert len(m)==2048
        a=np.array(m)
        err=np.linalg.norm(a[:,1:3]-a[:,3:5],axis=1)
        print(name,sum(err<30),len(a),np.round(np.nanquantile(err,[.5,.9,.95]),2),round(np.nanmedian(a[:,5]-a[:,0]),4))
if __name__=='__main__':{'gem':gem,'webb':webb}[sys.argv[1]](sys.argv[2])
