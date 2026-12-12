"""Supplementary independent Pan-STARRS1 static templates for ZTF science images."""
from validate import *
from screen import get
from pixels import fetch, path, fits, io, WCS
from subtract import peaks, gaussian_filter, mad
from scipy.ndimage import map_coordinates

def ps1(h):
    base='https://ps1images.stsci.edu/cgi-bin/'; ff=h['filefracday'];band=h['filtercode'][-1]
    center=dict(ra='%.8f'%h['ra'],dec='%.8f'%h['dec'])
    names=get(base+'ps1filenames.py',dict(**center,filters=band),ff+'.ps1.tbl').decode().splitlines()
    filename=names[1].split()[7]; b=get(base+'fitscut.cgi',dict(**center,red=filename,size=800,format='fits'),ff+'.ps1.fits')
    with fits.open(io.BytesIO(b)) as f:
        head=f[0].header;arr=f[0].data.astype(float)
    if 'BOFFSET' in head and 'BSOFTEN' in head:arr=head['BOFFSET']+2*head['BSOFTEN']*np.sinh(arr*np.log(10)/2.5)
    return arr,head

def products(h):
    ref,hdr=ps1(h);sci,head=fetch(h);w=WCS(head);rw=WCS(hdr);x0,y0=w.all_world2pix([[h['ra'],h['dec']]],0)[0]
    y,x=np.indices(sci.shape);sx,sy=rw.all_world2pix(*w.all_pix2world(x,y,0),0)
    sig=max(.75,float(h['seeing'])/2.355)
    ref=gaussian_filter(np.nan_to_num(ref-np.nanmedian(ref)),max(1.,4*np.sqrt(max(.1,sig**2-.5**2))))
    tmpl=map_coordinates(ref,[sy,sx],order=3);tmpl/=mad(tmpl[(sx>10)&(sy>10)&(sx<790)&(sy<790)])
    valid=(sx>20)&(sy>20)&(sx<780)&(sy<780)&(np.hypot(x-x0,y-y0)>min(35,max(8,h['a3']+4)))&np.isfinite(sci)&(abs(tmpl)<250)
    A=np.stack([np.roll(tmpl,(j,k),(0,1)) for j in range(-2,3) for k in range(-2,3)]+[np.ones_like(x),x/100,y/100],axis=-1)
    good=valid.copy();bg=np.nanmedian(sci)
    for _ in range(4):
        a=A[good];b=sci[good]-bg;sol=np.linalg.solve(a.T@a+np.diag([100]*25+[0]*3),a.T@b)
        diff=sci-bg-A@sol; noise=mad(diff[good]);good=valid&(np.abs(diff)<4*noise)
    sm=gaussian_filter(np.nan_to_num(diff),sig);sn=sm/mad(sm[good]);sn[:5,:]=sn[-5:,:]=sn[:,:5]=sn[:,-5:]=0
    return sci,tmpl,diff,sn,w,x0,y0,sig,noise
if __name__=='__main__':
    table=predictions(); results=[]
    for h in split()[1]:
        if not (cache/(path(h).split('/')[-1]+'.cut.fits')).exists():continue
        r=table[h['filefracday']];p=products(h);row=assess(h,r,p);print(row,flush=True);results.append(row)
        time.sleep(1)
    savejson('supplementary_ps1.json',results)
