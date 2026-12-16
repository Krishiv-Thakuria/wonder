"""Visualize the three unstacked detector cutouts at the Gaia-registered forecast."""
from decam_g5test import *
def figure():
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from scipy.ndimage import map_coordinates
    q=pd.read_csv(root/'test.csv').set_index('expnum')
    a=pd.read_csv(dest/'mosaic.csv').set_index('expnum')
    fig=plt.figure(figsize=(11,5.2),facecolor='#f9faf8')
    ink='#152534'
    fig.text(.043,.913,'G5sd1ur    /    Three DECam image tests',size=18,weight='bold',color=ink)
    fig.text(.044,.845,'Cyan marks the 17-position prediction. Each panel spans 14 arcseconds. North is up and east is left.',size=11,color='#445a66')
    for j,(label,n,_) in enumerate(frames()):
        r=q.loc[n];v=a.loc[n];path=root/f'{label}-{n}.fits'
        h=fits.getheader(path);im=fits.getdata(path).astype(float)
        good=np.isfinite(im)&(im!=0.)
        m,s=robust(im[good])
        im=np.where(good,(im-m)/s,0.)
        y,x=np.mgrid[-7:7:250j,7:-7:250j]
        pos=unproject(np.c_[x.ravel()+r.east,y.ravel()+r.north],[v.pra,v.pdec])
        uv=wcs(h).all_world2pix(pos,0,quiet=True).T
        smooth=gaussian_filter(im,1.)
        t=mad(smooth[good])
        img=map_coordinates(smooth,uv[::-1],order=1).reshape(x.shape)/t
        ax=fig.add_axes([.044+.315*j,.23,.287,.535])
        ax.imshow(img,origin='lower',extent=[-7,7,-7,7],cmap='gray',vmin=-2.6,vmax=5.1)
        ax.axis('off')
        for side in [-1,1]:
            ax.plot([side*1.4,side*2.7],[0,0],color='#52ffeb',lw=1.6)
            ax.plot([0,0],[side*1.4,side*2.7],color='#52ffeb',lw=1.6)
        ax.set_title(f'{v.dateobs_center[:10]}    /    {n}',color=ink,size=11,weight='bold',pad=8)
        ax.text(.5,-.104,f'Offset {r.miss:.2f}″    ·    Response {r.value:.2f}',ha='center',transform=ax.transAxes,color=ink,size=11)
    fig.text(.044,.055,'Individual i-band exposures smoothed by 1 pixel for display. Response uses the local background scale.',color='#445a66',size=10.5)
    fig.savefig(root/'forecasts.png',dpi=135)
    plt.close(fig)
if __name__=='__main__':figure()
