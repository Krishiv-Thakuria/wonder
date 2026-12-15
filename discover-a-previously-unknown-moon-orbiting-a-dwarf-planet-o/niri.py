"""Dither sky removal and astrometry of Gemini NIRI frames."""
from gemini import *
import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi
from collections import defaultdict
def groups():
    g=defaultdict(list)
    for r in niri():
        if (cache/r['filename']).exists():g[(r['ut_datetime'][:10],r['filter_name'],r['exposure_time'])].append(r)
    return g
def load(rs):
    ims=[];shifts=[]
    for r in rs:
        with fits.open(cache/r['filename']) as hdus:
            h=hdus[0].header
            cd=np.array([[h['CD1_1'],h['CD1_2']],[h['CD2_1'],h['CD2_2']]])
            d=np.array([(h['RA']-h['CRVAL1'])*np.cos(np.deg2rad(h['DEC'])),h['DEC']-h['CRVAL2']])
            shifts.append(np.linalg.solve(cd,d)+[h['CRPIX1']-1,h['CRPIX2']-1])
            ims.append(hdus[1].data.astype('float32'))
    cube=np.stack(ims)
    sky=np.median(cube,axis=(1,2))
    flat=np.median(cube/sky[:,None,None],axis=0)
    good=(flat>.6)&(flat<1.4)
    cube=cube/np.where(good,flat,1)-sky[:,None,None]
    cube[:,~good]=0
    cube-=np.median(cube,axis=2)[:,:,None]
    cube-=np.median(cube,axis=1)[:,None,:]
    return cube,np.array(shifts)
def maxima(a,count=10):
    m=ndi.gaussian_filter(np.minimum(a,np.median(abs(a))*30),1.4)
    peaks=(m==ndi.maximum_filter(m,11))
    y,x=np.where(peaks)
    return sorted([(round(float(m[j,i]),2),int(i),int(j)) for j,i in zip(y,x)],reverse=True)[:count]
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]!='J' or len(rs)<4:continue
        a,p=load(rs)
        print(key,len(rs),p[:3])
        for i in range(min(3,len(rs))):print(maxima(a[i],4))
        y,x=np.mgrid[-140:141,-140:141]
        stack=np.median([ndi.map_coordinates(im,[y+v,x+u],order=1) for im,(u,v) in zip(a,p)],axis=0)
        print('stack',maxima(stack,6))
