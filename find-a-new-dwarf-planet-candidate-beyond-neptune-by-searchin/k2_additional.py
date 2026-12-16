"""Reserve two independent groups between the early and late K2 sequences."""
from k2_extend import *
additional=base/name/'middle'
def window():
    j=np.arange(60)
    a=1056+4*j+np.random.default_rng(18091).integers(0,4,len(j))
    return a[np.r_[j[::2],j[1::2]]]
def gather():
    orig=archive.root,archive.keys
    try:
        archive.root=additional
        archive.keys=window
        archive.collect()
    finally:
        archive.root,archive.keys=orig
if __name__=='__main__':gather()
