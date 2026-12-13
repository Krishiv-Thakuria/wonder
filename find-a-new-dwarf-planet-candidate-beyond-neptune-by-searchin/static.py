"""Check the implausibly bright nominal solution for TMO0350."""
from sky import DATA,AS,vec,basis,norm
from recover import itf
from pixels import gaia_xy
from gaia import fetch_gaia
import numpy as np
if __name__=='__main__':
    a=itf('TMO0350')
    mid=a['mjd'].mean()
    u=vec(a['ra'],a['dec'])
    origin=(a['ra'].mean(),a['dec'].mean())
    xy=AS*(u-vec(*origin))@basis(vec(*origin))[:2].T
    print('stationary radial rms arcsec',np.sqrt(np.mean(norm(xy)**2)))
    cat=fetch_gaia(*origin,.007)
    pos=gaia_xy(cat,mid,origin)
    cat['separation']=norm(pos)
    print(cat.nsmallest(4,'separation').round(6).to_string(index=False))

def tests():
    import requests,time,pandas as pd
    from identify import ident
    from anchors import Arc
    from sky import planet,SYSTEM,unit
    a=itf('TMO0350')
    b=Arc(a)
    u=vec(a['ra'][0],a['dec'][0])
    solar=unit(planet(b.t,10)-b.o)
    print('elongation range',np.rad2deg(np.arccos(solar@u))[[0,-1]])
    for r in [10,20,30,40,70,100,150,200,300,400]:
        st,chi,err=b.profile(r,0.)
        print('radius, residual, speed/escape',r,err.round(4),norm(st[0,3:])/np.sqrt(2*SYSTEM/r))
    ra,dec=a['ra'].mean(),a['dec'].mean()
    for kind in 'ac':
        try: print('JPL',kind,str(ident('tmo',a['mjd'][0],'673',ra,dec,.015,kind))[:600],flush=True)
        except Exception as err:print('JPL error',str(err)[:150],flush=True)
    for table in ['mean','stack']:
        p=DATA/('tmo-'+table+'.csv')
        if not p.exists():
            url='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/'+table+'.csv'
            r=requests.get(url,params={'ra':ra,'dec':dec,'radius':.005},timeout=120)
            r.raise_for_status()
            p.write_bytes(r.content)
            time.sleep(4)
        cat=pd.read_csv(p)
        suf='Mean' if table=='mean' else 'Stack'
        co=vec(cat['ra'+suf].values,cat['dec'+suf].values)
        cat['sep']=norm(co-vec(ra,dec))*AS
        keep=['objID','ra'+suf,'dec'+suf,'sep']+[x+('Mean' if table=='mean' else '')+'PSFMag' for x in 'grizy']
        print(table,cat.nsmallest(4,'sep')[keep].round(6).to_string(index=False))
if __name__=='__main__':tests()

def image_test():
    import requests,time,io,pandas as pd
    from ps1 import base,retrieve
    from ps1_measure import filtered,mad
    from astropy.io import fits
    from astropy.wcs import WCS
    a=itf('TMO0350')
    x,y=a['ra'].mean(),a['dec'].mean()
    p=DATA/'tmo-images.txt'
    if not p.exists():
        r=requests.get(base+'ps1filenames.py',params=dict(ra=x,dec=y,filters='gri',type='stack'),timeout=120)
        r.raise_for_status()
        p.write_bytes(r.content)
        time.sleep(3)
    df=pd.read_csv(p,sep=r'\s+')
    df['pred_ra']=x
    df['pred_dec']=y
    for r in df.drop_duplicates('filter').itertuples():
        path=retrieve(r,480)
        h=fits.getheader(path)
        data=fits.getdata(path).astype(float)
        if 'BOFFSET' in h and 'BSOFTEN' in h:
            data=h['BOFFSET']+2*h['BSOFTEN']*np.sinh(data*np.log(10)/2.5)
        u,v=WCS(h,naxis=2).all_world2pix([[x,y]],0)[0]
        Y,X=np.mgrid[:data.shape[0],:data.shape[1]]
        radius=np.hypot(X-u,Y-v)*.25
        bg=np.nanmedian(data[(radius>36)&(radius<50)])
        noise=mad(data[np.isfinite(data)&(radius>36)&(radius<50)])
        print(r.filter,'pixel',u,v,'median ring levels relative to background scatter')
        for lo,hi in [(0,1),(1,2),(2,4),(4,8),(8,12),(12,20)]:
            print(lo,hi,round((np.nanmedian(data[(radius>=lo)&(radius<hi)])-bg)/noise,2))
        cut=(data[round(v)-120:round(v)+120,round(u)-120:round(u)+120]-bg)/noise
        np.save(DATA/f'tmo-{r.filter}.npy',cut)
if __name__=='__main__':image_test()
