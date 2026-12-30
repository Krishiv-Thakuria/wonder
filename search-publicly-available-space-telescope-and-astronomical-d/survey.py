"""Aggregate all products. No online requests. Rerun after all survey steps."""
import numpy as np
import pandas as pd
import json
from common import O
from download import sample
from controls import RESULT,plt,TEAL,INK,ORANGE
from scan import CUT
from validate import PERIOD_CUT


def read(name):
    return pd.read_csv(O/(name+'.csv'))


def save(d,name):
    d.to_csv(RESULT/(name+'.csv'),index=False,float_format='%.11g')


def collect():
    obs=sample()
    stats=read('stats')
    widths=read('widths')
    periodic=read('periods')
    long=read('longperiod')
    check=read('check_periodic')
    null=read('check_null')
    single=read('check_single')
    rapid=read('confirmed')
    assert len(stats)==len(obs)==len(read('rapid'))==len(periodic)//2==len(long)//4
    assert not stats.duplicated(['tic','sector']).any()
    assert len(check)==5*(stats.sap>0).sum() and len(null)==3*(stats.sap>0).sum()
    print('totals',len(stats),stats.tic.nunique(),obs.GaiaEDR3.nunique(),int(stats.good.sum()),
          int(stats.total.sum()),int(widths.tests.sum()),stats.crowd.median())
    cols=['tic','sector']
    meta=obs[cols+['Tmag','WDJname','GaiaEDR3','RA_ICRS','DE_ICRS','product']].merge(
        stats[cols+['camera','ccd','crowd','fraction','good','total']],on=cols,validate='1:1')
    save(meta,'observations')
    ev=read('events')
    e=ev[ev.score>=CUT].copy()
    e['balanced']=(abs(e.wing)<6)&(e.maxshare<.75)
    e['minutes']=2*e.k
    e['depth_aperture']=e.delta/e.base
    e=e.merge(meta[cols+['crowd','WDJname']],on=cols)
    p=periodic[periodic.score>=PERIOD_CUT].merge(meta[cols+['crowd','WDJname']],on=cols)
    l=long[long.score>=PERIOD_CUT].merge(meta[cols+['crowd','WDJname']],on=cols)
    l['supported_cut']=(l.supported>=3)&(l.leave_out>=6)
    print('events',e.groupby('sign').tic.agg(['size','nunique']))
    print('balanced',e[e.balanced].groupby('sign').tic.agg(['size','nunique']))
    save(e.sort_values('score',ascending=False),'isolated')
    save(p.sort_values('score',ascending=False),'short_peaks')
    save(l.sort_values('score',ascending=False),'long_peaks')
    save(rapid.merge(meta.drop_duplicates('tic')[['tic','WDJname','GaiaEDR3']],on='tic'),'frequencies')
    print('rapid',len(rapid),(rapid.p_adjusted<=.05).sum())
    sets=[]
    for band,q in [('2h–2.5d',periodic),('2.5–10d',long[~long['null']]),
                 ('2.5–10d, supported',long[(~long['null'])&(long.supported>=3)&(long.leave_out>=6)])]:
        a=long[long['null']] if band!='2h–2.5d' else None
        if 'supported' in band:a=a[(a.supported>=3)&(a.leave_out>=6)]
        for direction,sgn in [('dim',1),('bright',-1)]:
            true=q[(q.sign==sgn)&(q.score>=8)]
            if a is None:
                total=len(null)
                ge=(null[direction]>=8).sum()
            else:
                total=len(obs)
                ge=((a.sign==sgn)&(a.score>=8)).sum()
            sets.append(dict(range=band,direction=direction,n_obs=len(obs),count=len(true),
                        TICs=true.tic.nunique(),n_scrambled=total,count_scrambled=ge,
                        scaled_scrambled=ge*len(obs)/total))
    scores=pd.DataFrame(sets)
    print(scores.round(3).to_string(index=False))
    save(scores,'controls_by_sign')
    train=check.groupby(['minutes','depth']).recovered.agg(['size','sum','mean']).reset_index()
    save(train,'train_recovery')
    lone=single.groupby(['minutes','depth'])[['usable','tested','recovered']].sum().reset_index()
    lone['overall']=lone.recovered/lone.tested
    lone['when_usable']=lone.recovered/lone.usable
    save(lone,'single_recovery')
    return scores,train,lone


def plot(scores,train,lone):
    fig,(ax,tw)=plt.subplots(1,2,figsize=(12.2,5.55),dpi=145)
    fig.subplots_adjust(top=.715,bottom=.21,left=.078,right=.965,wspace=.25)
    fig.text(.05,.9,'Repeating dips are easier to recover',weight='bold',fontsize=22,color=INK)
    fig.text(.05,.823,'Simulated losses of light in real TESS observations, including gaps, crowding and stellar variability.',fontsize=12,color=INK)
    for axis,d,col,title in [(ax,lone,'overall','A single dip at a random time'),
                             (tw,train,'mean','Repeated dips at an unknown period')]:
        for (w,q),c in zip(d.groupby('minutes'),[ORANGE,TEAL,'#4d6c99','#854e88']):
            axis.plot(100*q.depth,100*q[col],'-o',ms=5,lw=2,color=c,label=f'{w} min')
        axis.set_ylim(0,101)
        axis.set_title(title,color=INK,pad=8)
        axis.grid(axis='y',alpha=.18)
        axis.spines[['top','right']].set_visible(False)
        axis.legend(loc='upper left',frameon=False,ncol=2,fontsize=9)
        axis.set_xlabel('Fraction of target light blocked (%)')
    ax.set_ylabel('Recovered (%)')
    fig.text(.05,.044,'Left, exact-window response before event selection. Right, correct-period recovery in a full search. Vertical scales are shared.',
             fontsize=10,color=INK)
    fig.savefig(RESULT/'sensitivity.png')


if __name__=='__main__':plot(*collect())
