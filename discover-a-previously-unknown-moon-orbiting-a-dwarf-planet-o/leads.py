"""Check wide and double peaks among the GO 2418 targets."""
from nt import *
targets={'2003UR292':'035001_02101','2010KR59':'017001_02101','2005TB190':'025001_02101','2002XV93':'022001_03101','2015SO20':'052001_02101','2005EF298':'057001_02101'}
def members(name):
    return [(name,f'jw02418{targets[name]}_0000{i}_nrs1') for i in range(1,5)]
if __name__=='__main__':
    for n in targets:
        for pair in members(n):download(pair)
