"""Add the remaining fields, resolving duplicate IDs between foreground runs."""
from south_expandedpriors import *
from decam_hybrid import workspace,work
from decam_colortest import timed
from north_fields import all_visits
third=directory/'combined'
def extend(p=third):
    keys=['id','code','mjd','ra','dec','V']
    a=[]
    for f in sorted(area.glob('*-clean/*/seeds.csv.gz'))+sorted(area.glob('*-clean/*/hits.csv')):
        a.append(pd.read_csv(f)[keys])
    for f in sorted((area/'shortlist').glob('recovery-*/seeds.csv')):
        a.append(pd.read_csv(f)[keys])
    for f in sorted(workspace.glob('*/objects.csv.gz'))+sorted(workspace.glob('*/masters.csv.gz')):
        a.append(pd.read_csv(f).assign(code='W84')[keys])
    ex=all_visits()
    for f in sorted(workspace.glob('audit*/measure.csv.gz')):
        x=timed(pd.read_csv(f),ex)
        a.append(x.assign(id=x.objectid,code='W84')[keys])
    for f in sorted(work.glob('1???/verified.csv')):
        a.append(pd.read_csv(f).assign(code='W84')[keys])
    d=pd.concat(a,ignore_index=True)
    d=d[d.mjd.between(55500.,61500.)].drop_duplicates(['id','mjd','code'])
    ready=pd.concat([pd.read_csv(f/'targets.csv.gz',dtype={'id':str,'code':str}) for f in (base,second)])
    def key(x):return x.id+'_'+(x.mjd*100000).round().astype('int64').astype(str)
    d=d[~key(d).isin(key(ready))]
    print('additional',len(d),'station',d.code.value_counts().to_dict(),'positions',d.id.nunique(),flush=True)
    p.mkdir(exist_ok=True)
    d.to_csv(p/'targets.csv.gz',index=False)
if __name__=='__main__':
    if not (third/'targets.csv.gz').exists():extend()
    for name in ['NUMBR','UNNUM']:
        if not stop():run(name,third)
