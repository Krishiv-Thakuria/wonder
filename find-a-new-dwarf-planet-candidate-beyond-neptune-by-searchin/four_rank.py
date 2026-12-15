"""Account for every run and rank linked positions for independent checks."""
from four_years import *
def collect(folder):
    logs=[]
    objects=[]
    for f in sorted(folder.glob('???/stats.json')):
        s=json.loads(f.read_text())
        row={k:s[k] for k in ('tile','initial','wide','refined','results','tests')}
        row.update({f'count{j}':n for j,n in enumerate(s['counts'])})
        row.update({f'hit{j}':n for j,n in enumerate(s['hits'])})
        logs.append(row)
        if not row['results']:continue
        a=pd.read_csv(f.parent/'orbits.csv')
        q=pd.read_csv(f.parent/'positions.csv').set_index('id')
        for k,r in a.iterrows():
            d=q.loc[r.ids.split()]
            record=r.to_dict()
            record.update(tile=s['tile'],case=k,good=sum(d['flags']==0),
                maxErr=d.err.max(),nfilter=d['filter'].nunique(),label=folder.name)
            objects.append(record)
    return pd.DataFrame(logs),pd.DataFrame(objects)
def tally(show=True):
    sets=[]
    for f in sorted(base.glob('*-*-*')):
        l,o=collect(f)
        if not len(l):continue
        print(f.name,len(l),l.drop(columns='tile').sum().to_dict(),flush=True)
        if len(o):sets.append(o)
    if not sets:return
    s=pd.concat(sets,ignore_index=True).sort_values(['hold','rms']).reset_index(drop=True)
    if show:print(s[['label','tile','case','members','nights','rms','hold','r','H','dV','maxErr','good']].round(3).head(15).to_string(index=False))
    return s
if __name__=='__main__':tally()
