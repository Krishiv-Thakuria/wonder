"""Recover all of the three-night hypotheses in the largest cone in disjoint batches."""
from decam_colorfourth import *
def complete():
    w=work/'arc'
    name='107314_34106-17'
    p=w/name
    y=pd.read_csv(w/(name+'.csv.gz'))
    q=pd.read_csv(w/(name+'.arcs.csv'))
    names=set(q['first'])|set(q['second'])|set(q.third)
    a=[pd.read_csv(p/'measure.csv.gz')]
    d=y[y.id.isin(names-set(a[0].objectid))].sort_values('id')
    print('IDs',len(names),'additional',len(d),flush=True)
    for j in range(0,len(d),145):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        u=p/f'more-{j}'
        u.mkdir(exist_ok=True)
        live=not (u/'measure.csv.gz').exists()
        m=measure(d.iloc[j:j+145],u)
        if m is None:return
        a.append(m)
        if live and j+145<len(d):time.sleep(96)
    obs=pd.concat(a,ignore_index=True)
    assert obs.measid.is_unique and set(obs.objectid)==names
    obs.to_csv(p/'all.csv.gz',index=False)
    z=timed(obs,all_visits())
    r=pd.read_csv(work/'strong.csv').set_index('id',drop=False).loc[name.split('-')[0]]
    sols=fit(q,r,z)
    sols.to_csv(p/'allfits.csv',index=False)
    other=predict_more(p,sols,y,r)
    extra=other[(other.dV<1.25)&(other.gap>.5)]
    print('trials',len(q),'refined',len(sols),'fourth',extra.groupby('control').size().to_dict(),flush=True)
    print(sols.nsmallest(3,'H')[['ids','n','H','p','q','r']].round(4).to_string(index=False))
if __name__=='__main__':complete()
