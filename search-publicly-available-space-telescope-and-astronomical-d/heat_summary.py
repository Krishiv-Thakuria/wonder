"""Trace candidates from the initial score through the image and time checks."""
from heat_data import *
from scipy.stats import spearmanr


def read(name):return pd.read_csv(OUT/(name+'.csv'),dtype={'GaiaEDR3':str})


def summarize():
    d=read('isolated')
    p=read('positions')
    n=read('names')
    e=read('epochs')
    q=p.merge(n[['xrow','main_id']],on='xrow',how='left')
    date=e.groupby('xrow')
    q['visits']=q.xrow.map(date.size())
    for k in ['w1','w2']:
        q['span_'+k]=q.xrow.map(date[k].quantile(.90)-date[k].quantile(.10))
    q['candidate']=q.matched_to<0
    q['bounds']=q[['east3','north3','east4','north4']].abs().max(axis=1)>=9.89
    q['small_offsets']=(q.sep3<=.65)&(q.sep4<=3)&(q.anchor<=.5)
    for label,a in q.groupby('candidate'):
        print('candidates' if label else 'comparisons',len(a),'small',sum(a.small_offsets))
        print('median offsets',a[['sep2','sep3','sep4']].median().round(3).values)
        print('max spans',a[['span_w1','span_w2']].max().values)
        print('visits',a.visits.min(),a.visits.max())
    print(q[q.candidate&q.small_offsets][['xrow','main_id','sep3','sep4','visits','span_w1','span_w2']].round(3).to_string(index=False))
    q.to_csv(FIG/'positions.csv',index=False,float_format='%.11g')
    cols=['xrow','GaiaEDR3','designation','bp_rp','mg','Ksmag','W3mag','W4mag','dk3','dk4','z3','z4',
         'score','lat','pm','dist_x','nearby','bright','consistent','clean','quiet','single','field']
    d[cols].to_csv(FIG/'ranking.csv',index=False,float_format='%.10g')
    e[e.xrow==3778].to_csv(FIG/'infrared.csv',index=False,float_format='%.12g')
    return q


if __name__=='__main__':summarize()
