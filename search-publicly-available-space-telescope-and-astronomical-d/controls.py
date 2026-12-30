"""Positive controls excluded from the survey. Search without using ephemerides."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
from products import filenames
from download import lightcurve
from scan import analyze, read
from periodic import run

TESTS=[(267574918,"WD 1856+534 b",[14,15,19],1.4079405),
       (673440531,"J0404+1112",[70,71],0.1222940)]
RESULT=Path('findings')
INK='#142b45'
TEAL='#007363'
ORANGE='#b34823'


def main():
    rows=[]
    fig,axes=plt.subplots(1,2,figsize=(11,4.7),dpi=150)
    fig.subplots_adjust(top=.69,bottom=.23,left=.09,right=.97,wspace=.23)
    fig.text(.055,.91,"Two real eclipses hidden in noisy starlight",fontsize=20,weight='bold',color=INK)
    fig.text(.055,.835,"Stacking repeat visits at the strongest trial period reveals dips missed one at a time.",fontsize=12,color=INK)
    for ax,(tic,label,sectors,reference),color in zip(axes,TESTS,[TEAL,ORANGE]):
        stack=[]
        for sec in sectors:
            name=filenames(sec)[tic]
            path=lightcurve(name)
            result=analyze(path)
            r=run(path)
            score,p,j,k,n=r[r[:,0,0].argmax(),0]
            best=max([x['dim'] for x in result['widths']])
            m,t,cad,ok,f,e=read(path)
            rows.append(dict(tic=tic,sector=sec,product=name,crowd=m['crowd'],
                single=best,periodic=score,p_days=p/360,reference=reference,
                error_minutes=(p/360-reference)*1440,bright=r[:,1,0].max()))
            # Use the same phase convention as the FFA. A clock-corrected
            # period fit would be required for a precision ephemeris.
            phi=((cad[ok]-cad[0]+.5)/2-j-k/2+p/2)%p-p/2
            y=f[0,ok]
            res=(y-median_filter(y,61,mode="nearest"))/e[0,ok]
            stack.append(np.stack([phi*4,res]))
        x,y=np.concatenate(stack,axis=1)
        coords=np.arange(-30,31,2)
        bins=[y[(x>=a-1)&(x<a+1)] for a in coords]
        means=[np.mean(b) for b in bins]
        se=[np.std(b)/np.sqrt(len(b)) for b in bins]
        ax.axhline(0,color='#8096a6',lw=1,ls='--')
        ax.errorbar(coords,means,yerr=se,color=color,lw=1.7,marker='o',ms=4,elinewidth=.9,capsize=1.6)
        ax.set_title(f"{label}    /    {len(sectors)} sectors",loc="left",color=INK,weight='bold',fontsize=12,pad=9)
        ax.set_xlabel("Minutes from fitted center",color=INK)
        ax.spines[['right','top','left']].set_visible(False)
        ax.grid(axis='y',alpha=.2)
        ax.tick_params(colors=INK)
    axes[0].set_ylabel('Flux residual / cadence error',color=INK)
    fig.text(.055,.055,"TESS  •  Two-minute bins, mean ± standard error. Times aligned separately by sector. Both systems were previously known.",fontsize=9,color=INK)
    fig.savefig(RESULT/'controls.png')
    plt.close(fig)
    d=pd.DataFrame(rows)
    d.to_csv(RESULT/'controls.csv',index=False,float_format="%.9g")
    print(d.drop(columns=['product']).round(6).to_string(index=False))
    assert (d.error_minutes.abs()<.5).all()
    assert (d.periodic>d.bright).all()


if __name__=='__main__': main()
