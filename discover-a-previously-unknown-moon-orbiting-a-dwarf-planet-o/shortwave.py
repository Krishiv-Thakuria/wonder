"""Approximate brightness priors for visible and near-infrared checks."""
from colors import *
if __name__=='__main__':
    a,w,h=loadobs(products[0])
    for lo,hi in [(.6,.7),(.65,.75),(.7,.9),(.9,1.1),(1.1,1.4),(2.,2.1),(2.2,2.33)]:
        m=image(a,w,lo,hi)
        print(lo,hi,'fixed ratio',round(fit(m,.245,-2.405),4),'free east north ratio',constrained(m)[:3].round(4))
