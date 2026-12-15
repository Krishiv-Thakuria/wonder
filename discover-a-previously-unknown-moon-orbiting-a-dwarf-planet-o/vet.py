"""Inspect spectral peaks, dither motion, and independent 2005 TB190 HST images."""
from leads import *
import tb
import search
def vet(name):
    for j,(n,o) in enumerate(members(name)):
        a,w,h=loadobs(o)
        m=image(a,w,.9,2.4)
        y,x=np.indices(m.shape)
        center=np.array([m.shape[1]//2,len(m)//2])
        r=np.hypot(x-center[0],y-center[1])
        s=ndi.gaussian_filter(np.nan_to_num(m),.65)
        cy,cx=np.unravel_index(np.where(r<4,s,-np.inf).argmax(),s.shape)
        y,x=np.where((s==ndi.maximum_filter(s,3))&(r<17))
        loc=np.array([h['MT_RA'],h['MT_DEC']])
        if not j:start=loc
        delta=36000*(start-loc)*[-np.cos(np.deg2rad(start[1])),1]
        nom=np.array([h['CRPIX1']-1,h['CRPIX2']-1])+(loc-[h['CRVAL1'],h['CRVAL2']])*36000*[-np.cos(np.deg2rad(loc[1])),1]
        print(name,j+1,'nominal',np.round(nom,1),'background shift',np.round(delta,1),'central',(int(cx),int(cy)),'peaks (flux,x,y)')
        print([(round(float(v),2),int(i),int(j)) for v,i,j in sorted(zip(s[y,x],x,y),reverse=True)[:5]])
        if n=='2005TB190':
            from nt_motion import constrained
            print('close fit',np.round(constrained(m)[:3],3))
def hst():
    maps=search.maps([r for r in tb.obs() if r['filters'] in ('F606W','F814W')])
    assert len(maps)==4
    z=np.array([v[2] for v in maps])
    for v,i,j in search.peaks(search.combine(z))[:4]:
        print('HST',round(v,2),i,j,np.round(maps[0][1]@[i,j],3),np.round(z[:,j+39,i+39],2))
if __name__=='__main__':
    hst()
    for n in targets:vet(n)
