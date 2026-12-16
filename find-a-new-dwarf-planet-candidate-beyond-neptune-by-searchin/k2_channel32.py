"""Repeat the calibrated long search on a second C9 superstamp channel."""
from k2_dense import *
import k2_observe as archive
channel='ch32-c92'
vis=base/channel/'visits'
rectangle=np.s_[20:967,224:1112]
def order():
    a=keys()
    return a[a!=1722]
def gather():
    original=archive.name,archive.root,archive.keys
    try:
        archive.name=channel
        archive.root=vis
        archive.keys=order
        archive.collect()
    finally:
        archive.name,archive.root,archive.keys=original
if __name__=='__main__':gather()
