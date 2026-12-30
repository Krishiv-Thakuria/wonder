"""Revisit long events with the original aperture and a second sky model."""
from scan import read,O
from download import lightcurve
import numpy as np
import pandas as pd
from field import target,pixels
from astropy.io import fits
from controls import RESULT,plt,INK,TEAL,ORANGE


def select():
    data=O/'hours.csv'
    d=pd.read_csv(data if data.exists() else RESULT/'hour_peaks.csv')
    rows=d[d.score>=8].sort_values('score',ascending=False)
    if data.exists():
        print('valid center-duration pairs',d[d.sign==1].n.sum())
        print(rows.groupby('sign').tic.agg(['size','nunique']))
        rows.to_csv(RESULT/'hour_peaks.csv',index=False,float_format='%.13g')
    return rows[rows.sign==1].drop_duplicates('tic')



def diagnose(r):
    s=target(r.tic,r.sector)
    m,t,cad,ok,f,e=read(lightcurve(s['product']))
    with fits.open(pixels(s)) as h:
        ap=(h[2].data.astype(int)&2)>0
        d=h[1].data
        assert np.array_equal(d['CADENCENO'],cad)
        raw=d['FLUX'].astype(float)+d['FLUX_BKG'].astype(float)
    x=(t-r.btjd)*24
    use=(abs(x)<30)&ok
    raw=raw[use]
    raw-=np.nanmedian(raw,axis=0)
    new=raw[:,ap].sum(axis=1)-ap.sum()*np.nanmedian(raw[:,~ap],axis=1)
    z=f[0,use]
    xx=x[use]
    level=np.median(z)
    z=z-level
    new-=np.median(new)
    on=abs(xx)<r.k/2
    off=(abs(xx)>r.k/2+1)&(abs(xx)<1.5*r.k+1)
    def loss(y):
        return np.median(y[off])-np.median(y[on])
    bins=np.arange(-30,30.01,.25)
    q=np.digitize(xx,bins)
    def block(y):
        return np.array([np.median(y[q==j]) if (q==j).sum()>=4 else np.nan for j in range(1,len(bins))])
    a,b=block(z),block(new)
    row=dict(tic=r.tic,sector=r.sector,btjd=r.btjd,hours=r.k,score=r.score,
         sap_loss=loss(z),new_loss=loss(new),low=np.nanmin(b),high=np.nanmax(b),star_estimate=level*m['crowd'])
    return row,(bins[:-1]+.125,a,b)


def show():
    fig,axes=plt.subplots(5,3,figsize=(13,13),dpi=95)
    fig.subplots_adjust(hspace=.62,wspace=.29,left=.075,bottom=.062,top=.86,right=.974)
    fig.text(.054,.945,'Thirteen fields with apparent long dips',fontsize=23,weight='bold',color=INK)
    fig.text(.054,.903,'TESS    /    Each panel covers 60 hours. The shaded region shows the selected window.',color=INK,fontsize=13)
    fig.supylabel('Change in aperture flux (electrons per second)',color=INK,x=.008,fontsize=12)
    fig.supxlabel('Hours from the selected time',color=INK,y=.012,fontsize=12)
    fig.text(.407,.143,'Pipeline sky subtraction',color=ORANGE,fontsize=14,weight='bold')
    fig.text(.407,.109,'Local sky estimate',color=TEAL,fontsize=14,weight='bold')
    fig.text(.407,.067,'The two estimates use the same aperture. Each curve is centered on its median.',color=INK,fontsize=10)
    rows=[]
    for ax,r in zip(axes.flat,select().itertuples()):
        row,(t,a,b)=diagnose(r)
        rows.append(row)
        ax.axvspan(-r.k/2,r.k/2,alpha=.3,color='#ffd783')
        ax.plot(t,a,color=ORANGE,lw=1.3)
        ax.plot(t,b,color=TEAL,lw=1.25)
        ax.set_title(f'TIC {r.tic}    /    sector {r.sector}',fontsize=10,color=INK)
        ax.set(xticks=[-24,-12,0,12,24],xlim=(-30,30))
        ax.spines[['right','top']].set_visible(False)
    for ax in list(axes.flat)[len(rows):]:ax.axis('off')
    d=pd.DataFrame(rows)
    print(d.round(2).to_string(index=False))
    d.to_csv(RESULT/'hour_pixels.csv',index=False,float_format='%.10g')
    fig.savefig(RESULT/'hours.png')


if __name__=='__main__':show()
