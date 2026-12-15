"""Diagnostic with independent reflected apertures and no spectral template."""
from spectrum import *
import os
os.environ.setdefault('MPLCONFIGDIR',str(cache.resolve()/'mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ink='#142e37'
fig,ax=plt.subplots(figsize=(10,5.6),facecolor='#f7f6f0')
fig.subplots_adjust(left=.098,right=.956,bottom=.267,top=.78)
fig.text(.049,.9,'The same change in contrast on opposite sides',fontsize=18,weight='bold',color=ink)
fig.text(.05,.84,'2004 NT33   /   JWST NIRSpec   /   Signal at 0.26″ minus its mirror image, divided by the central signal',fontsize=10,color=ink)
for o,c,label in zip(products,['#126885','#be4d21'],['2022  South','2024  Northeast']):
    w,a=extract(o)
    grid=np.arange(2.91,4.61,.04)
    v=np.array([np.nanmedian(a[(w>=t-.02)&(w<t+.02)],axis=0) for t in grid])
    ax.plot(grid,v[:,1]/v[:,0],'.-',color=c,lw=1.6,label=label)
    ax.plot(grid,v[:,2]/v[:,0],'--',color=c,lw=1,alpha=.78)
ax.set_xlim(2.88,4.62)
ax.axhline(0,lw=.6,color='#657880')
ax.spines[['top','right','left']].set_visible(False)
ax.set_xlabel('Wavelength (μm)',color=ink)
ax.set_ylabel('Relative signal',color=ink)
ax.grid(axis='y',alpha=.22)
ax.legend(loc='upper right',frameon=False,ncol=2)
fig.text(.05,.107,'Solid lines follow the candidate. Dashed lines use the same apertures turned 90°. Bin width is 0.04 μm.',fontsize=10,color=ink)
fig.text(.05,.061,'The central source dims near 3 μm. These ratios include light from both fitted locations and residual optical effects.',fontsize=9.5,color='#4b606a')
fig.savefig('contrast.png',dpi=140)
