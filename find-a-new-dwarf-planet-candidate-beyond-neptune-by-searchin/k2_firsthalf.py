"""Test early C9a superstamp positions before the break in the K2 observing sequence."""
from k2_previous import *
initial='ch31-c91'
left=base/initial/'visits'
def choices():
    j=np.arange(54)
    a=28+22*j+np.random.default_rng(5108).integers(0,19,len(j))
    return a[np.r_[j[::2],j[1::2]]]
def gather():
    orig=archive.name,archive.root,archive.keys
    try:
        archive.name=initial
        archive.root=left
        archive.keys=choices
        archive.collect()
    finally:
        archive.name,archive.root,archive.keys=orig
if __name__=='__main__':gather()
