"""Two separately reduced time series earlier in C9b for the K2 test."""
from k2_extend import *
previous=base/name/'previous'
def sequence():
    a=np.arange(42)
    j=294+18*a+np.random.default_rng(6967).integers(0,12,len(a))
    return j[np.r_[a[::2],a[1::2]]]
def collect():
    original=archive.root,archive.keys
    try:
        archive.root=previous
        archive.keys=sequence
        archive.collect()
    finally:
        archive.root,archive.keys=original
if __name__=='__main__':collect()
