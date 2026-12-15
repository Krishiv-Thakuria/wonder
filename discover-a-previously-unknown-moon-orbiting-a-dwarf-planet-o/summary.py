"""Nominal recovery by radial band at fixed empirical threshold."""
import numpy as np,sys
rows=np.loadtxt(sys.argv[1],usecols=(1,2,3,4,5))
assert rows.shape==(20480,5)
assert np.array_equal(rows[:,0],np.repeat(np.arange(4096),5))
assert np.array_equal(rows[:,2],np.tile(np.arange(5,10),4096))
for lo,hi in [(3500,5000),(5000,7000),(7000,9000),(9000,11001),(3500,11001)]:
    for dm in range(5,10):
        r=rows[(rows[:,1]>=lo)&(rows[:,1]<hi)&(rows[:,2]==dm)]
        print(lo,hi,dm,len(r),((r[:,3]>4.750)&(r[:,4]<=1.5)).sum(),(r[:,4]<=1.5).sum())
