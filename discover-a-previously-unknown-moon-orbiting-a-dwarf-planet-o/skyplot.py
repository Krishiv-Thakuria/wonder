"""Sky-oriented comparison at matched wavelength and scale."""
from epochs import *
import os
os.environ.setdefault('MPLCONFIGDIR',str(cache.resolve()/'mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
fig=plt.figure(figsize=(11.8,6.6),facecolor='#f7f6f0')
fig.text(.053,.91,'A possible companion to (444030) 2004 NT33',fontsize=22,weight='bold',color='#142e37')
fig.text(.054,.862,'JWST / NIRSpec    •    3.4–4.1 μm median    •    North up, east left    •    0.1 arcsec per pixel',fontsize=11,color='#355464')
for j,o in enumerate(products):
    a,w,h=loadobs(o)
    m=image(a,w,3.4,4.1)
    u,v,q,dx,dy,d,*_=analyze(m)
    x,y=round(u),round(v)
    g=m[y-6:y+7,x-6:x+7]
    g=g-np.nanmedian(g)
    g/=np.nanmax(g)
    ax=fig.add_axes([.054+j*.476,.225,.294,.528])
    ext=np.array([x-u-6.5,x-u+6.5,y-v-6.5,y-v+6.5])*.1
    ax.imshow(g,origin='lower',extent=ext,interpolation='nearest',cmap='magma',norm=PowerNorm(.45,0,1))
    ax.set_xticks([]);ax.set_yticks([])
    ax.set_title(['6 Dec 2022    /    PRISM','7 Nov 2024    /    G395M'][j],loc='left',pad=10,fontsize=12,color='#142e37',weight='bold')
    ax.annotate('',(dx*.1+.09,dy*.1),(.47,dy*.1),arrowprops={'arrowstyle':'->','color':'#76e9db','lw':1.7})
    ax.plot([-.51,-.31],[-.50,-.50],lw=2,color='white')
    ax.text(-.41,-.46,'0.2″',color='white',ha='center',fontsize=10)
    x0=.364+j*.476
    for k,(lab,num) in enumerate([('Separation',f'{d*.1:.2f}″'),('Direction',f'{np.degrees(np.arctan2(-dx,dy))%360:.0f}°'),('Peak ratio',f'{q:.2f}')]):
        fig.text(x0,.669-.145*k,lab,fontsize=10,color='#486270')
        fig.text(x0,.62-.145*k,num,fontsize=16,weight='bold',color='#142e37')
fig.text(.054,.145,'Arrows mark the fitted secondary. Each panel uses its own peak brightness and the same nonlinear stretch.',fontsize=10.5,color='#223e48')
fig.text(.054,.092,'Approximate two-Gaussian fits. Direction is measured east of north. The two observations leave the orbit uncertain.',fontsize=10,color='#4b606a')
fig.savefig('nt33.png',dpi=155)
