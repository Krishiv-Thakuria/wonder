"""Does the much fainter midpoint eclipse occur at the same sky position?"""
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import shift, map_coordinates
from cutouts import cutout
from controls import RESULT, plt, INK, TEAL, ORANGE

AP=22868366
# Optical ephemeris in BTJD TDB from the primary events alone.
T0,P=4341.89055,2.45777641
PHASES=np.arange(10,41)/50


def load_sector(s):
    with fits.open(cutout(AP,s)) as h:
        data=h[1].data
        raw=data['FLUX'].astype(float)
        ok=(data['QUALITY']==0)&np.isfinite(data['TIME'])&np.isfinite(raw).all(axis=(1,2))
        t=data['TIME'][ok]
        image=raw[ok]
    # Remove the constant scene, then a frame-dependent sky level.
    image-=np.median(image,axis=0)
    image-=np.median(image,axis=(1,2))[:,None,None]
    return t,image


def event_maps(t,image,phase):
    n=np.rint((t-T0)/P-phase).astype(int)
    dt=(t-T0-(n+phase)*P)*24
    out=[]
    for k in np.unique(n):
        d=dt[n==k]
        y=image[n==k]
        on=abs(d)<.65
        early=(d>-4.5)&(d<-2.5)
        late=(d>2.5)&(d<4.5)
        if min(on.sum(),early.sum(),late.sum())<2:continue
        # Baseline linear interpolation at the observed central mean time.
        w=(d[on].mean()-d[early].mean())/(d[late].mean()-d[early].mean())
        z=(1-w)*y[early].mean(axis=0)+w*y[late].mean(axis=0)-y[on].mean(axis=0)
        out.append(z-np.median(z))
    return np.array(out)


def translate(z,dx,dy):
    return shift(z,(dy,dx),order=3,mode='constant')


def align(z,r):
    # Unit distance to the white dwarf in each sky frame. Intended for display.
    v,u=np.mgrid[-2:2.001:.04,-2:2.001:.04]
    dx=r.wd_x-r.src_x
    dy=r.wd_y-r.src_y
    return map_coordinates(z,[r.src_y+dy*u+dx*v,r.src_x+dx*u-dy*v],mode='constant',order=3)


def analyze():
    pos=pd.read_csv(RESULT/'eclipse_positions.csv')
    rows=[]
    maps=[]
    for r in pos[pos.aperture==AP].itertuples():
        t,y=load_sector(r.sector)
        base=event_maps(t,y,0)
        primary=np.median(base,axis=0)
        wd=translate(primary,r.wd_x-r.src_x,r.wd_y-r.src_y)
        # Compare with the primary difference pattern and an otherwise
        # identical source displaced to the white dwarf. Fit native pixels.
        iy,ix=np.indices(primary.shape)
        region=np.hypot(ix-r.src_x,iy-r.src_y)<2.8
        x=np.array([primary,wd,np.ones_like(wd)])[:,region].T
        # A second model uses the two Gaia positions, does not learn a
        # template from this sector, and allows a symmetric background area.
        def gaussian(cx,cy):
            return np.exp(-.5*((ix-cx)**2+(iy-cy)**2)/.7**2)
        region2=np.hypot(ix-(r.src_x+r.wd_x)/2,iy-(r.src_y+r.wd_y)/2)<3
        x2=np.array([gaussian(r.src_x,r.src_y),gaussian(r.wd_x,r.wd_y),
                     np.ones_like(wd)])[:,region2].T
        p2=np.linalg.lstsq(x2,primary[region2],rcond=None)[0][0]
        assert p2>0
        for f in PHASES:
            frames=event_maps(t,y,f)
            frame=np.median(frames,axis=0)
            a,b,c=np.linalg.lstsq(x,frame[region],rcond=None)[0]
            a2,b2,_=np.linalg.lstsq(x2,frame[region2],rcond=None)[0]/p2
            rows.append(dict(sector=r.sector,phase=f,n=len(frames),primary_events=len(base),
                       neighbor=a,white_dwarf=b,contrast=a-b,
                       gaussian_src=a2,gaussian_wd=b2,gaussian_contrast=a2-b2))
            if f==.5:
                maps.append([align(z,r)/primary.max() for z in (primary,frame-c)])
    d=pd.DataFrame(rows)
    a=d[d.phase==.5]
    values=a[['neighbor','white_dwarf','contrast','gaussian_src','gaussian_wd','gaussian_contrast']]
    print('events',a.n.sum(),'primaries',a.primary_events.sum())
    print(pd.DataFrame(dict(mean=values.mean(),se=values.sem(),
                    omit_min=(values.sum()-values.max())/(len(a)-1),
                    omit_max=(values.sum()-values.min())/(len(a)-1))))
    assert len(a)==8 and (a[['contrast','gaussian_contrast']]>0).all().all()
    assert d.groupby('phase').neighbor.mean().idxmax()==.5
    d.to_csv(RESULT/'midpoint_pixels.csv',index=False,float_format='%.10g')
    return d,np.mean(maps,axis=0)


def figure(d,maps):
    fig=plt.figure(figsize=(13,5.45),dpi=145)
    fig.text(.04,.883,'Both dips point to the same star',color=INK,weight='bold',fontsize=23)
    fig.text(.04,.807,'TIC 22868360    /    TESS images from eight visits, rotated so the white dwarf always lies to the right',
             color=INK,fontsize=12)
    fig.text(.04,.063,'Each image has its own brightness scale. Circles mark the proposed source and crosses mark the white dwarf. The plot uses original pixels.',
             fontsize=10,color=INK)
    for j,m in enumerate(maps):
        ax=fig.add_axes([.04+j*.247,.203,.224,.482])
        ax.imshow(m,extent=(-2.02,2.02,-2.02,2.02),origin='lower',vmin=-m.max()*.1,vmax=m.max(),
                  cmap='magma',interpolation='nearest')
        ax.set_title(['Deep eclipse','Faint dip halfway through'][j],color=INK,fontsize=12,pad=10)
        ax.scatter([0],[0],s=175,facecolors='none',edgecolors='#26e5fb',lw=2.2)
        ax.scatter([1],[0],s=155,marker='+',color='white',lw=2.2)
        ax.set(xticks=[],yticks=[])
    h=fig.add_axes([.587,.23,.379,.432])
    for col,lab,color in [('neighbor','Proposed source',TEAL),('white_dwarf','White dwarf',ORANGE)]:
        g=d.groupby('phase')[col]
        v=100*g.mean()
        se=100*g.sem()
        h.fill_between(v.index,v-se,v+se,color=color,alpha=.14,lw=0)
        h.plot(v.index,v,'.-',lw=1.6,color=color,label=lab)
    h.axhline(0,lw=.8,c=INK,alpha=.5)
    h.set(ylabel='Signal (% of deep eclipse)',xlabel='Fraction of cycle since deep eclipse',
          xlim=(.195,.805),ylim=(-5,9))
    h.spines[['right','top']].set_visible(False)
    h.legend(frameon=False,loc='upper left',fontsize=9)
    fig.savefig(RESULT/'midpoint.png')


if __name__=='__main__':figure(*analyze())
