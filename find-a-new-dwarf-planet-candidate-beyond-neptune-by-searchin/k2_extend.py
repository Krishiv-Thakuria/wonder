"""A different time window for the full-field K2 screen, immediately before the initial data."""
from k2_groups import *
import k2_observe as archive
early=base/name/'earlier'
def choose():
    a=np.arange(36)
    j=1300+8*a+np.random.default_rng(78311).integers(0,6,len(a))
    return j[np.r_[a[1::2],a[::2]]]
def gather():
    original=archive.root,archive.keys
    try:
        archive.root=early
        archive.keys=choose
        archive.collect()
    finally:
        archive.root,archive.keys=original
if __name__=='__main__':gather()
