"""Measure the direction of the third central moment without fitting a binary."""
import argparse
import numpy as np
from epochs import products
from asymmetry import data, inventory, file, cache, image
from scipy.ndimage import gaussian_filter

def moment(m, width):
    y,x=np.indices(m.shape)
    j,i=np.unravel_index(gaussian_filter(np.nan_to_num(m),.6).argmax(),m.shape)
    if np.hypot(j-len(m)//2,i-m.shape[1]//2)>=6:return
    d=np.hypot(x-i,y-j)
    sky=m[(d>6)&(d<=9)]
    v=m-np.nanmedian(sky)
    if not np.all(np.isfinite(v[d<=5])):return
    if not np.nanmax(v[d<=2])>40*1.4826*np.nanmedian(abs(v[(d>5)&(d<=8)])):return
    # Real north, imaginary east. Use the same circular weighting for all directions.
    z=(y-j)-1j*(x-i)
    c=0j
    for _ in range(100):
        weight=np.where(d<=5,v*np.exp(-.5*abs(z-c)**2/width**2),0)
        weight/=weight.sum()
        previous=c
        c=(weight*z).sum()
    if not abs(c-previous)<1.e-4:return
    u=z-c
    third=(weight*u*abs(u)**2).sum()
    return np.angle(third,deg=True)%360, abs(third)

def run(controls):
    if controls:
        paths = [(o, file(n, o)) for n, o in inventory()]
        paths.extend((p.stem, p) for p in sorted(cache.glob('jw04627-o*.npz')))
    else:
        paths = [(o, cache/(o+'.npz')) for o in products]
    for prefix in ('jw02418124', 'jw04627002'):
        exposures = sorted(cache.glob(prefix+'*_nrs1.npz'))
        if len(exposures) != 4:
            raise ValueError('Run nt_fetch.py and nt_second.py first')
        paths.extend((p.stem, p) for p in exposures)
    for name, path in paths:
        a, w = data(path)
        m = image(a, w, 3.4, 4.1)
        result = [moment(m, s) for s in (1.5, 2., 2.5)]
        if None in result:
            print('exclude', name)
            continue
        print(name, *[f'{angle:.1f} {strength:.4f}' for angle, strength in result], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--controls', action='store_true', help='Include the prism and grating comparison samples')
    run(parser.parse_args().controls)
