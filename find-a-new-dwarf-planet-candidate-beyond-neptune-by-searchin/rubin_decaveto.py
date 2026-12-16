"""Screen overlapping alert IDs and archived measurement coordinates for prior reports."""
from rubin_decaprior import *
from rubin_prior import sources
def overlaps(x,t,names,window=.004,arc=.85):
    u=cKDTree(vec(t.ra,t.dec))
    a,b=[],[]
    for i,js in enumerate(u.query_ball_point(vec(x.ra,x.dec),arc/AS)):
        for j in js:
            if abs(x.mjd.iloc[i]-t.mjd.iloc[j])<window:
                a.append(names.iloc[i])
                b.append(t.designation.iloc[j])
    return pd.DataFrame(dict(id=a,name=b)).drop_duplicates()

def reject(label):
    p=out/label
    w,a=sources()
    a=a.copy()
    a['designation']=a.designation.replace({'2000 QK252':'2025 NJ194'})
    x=pd.read_csv(p/'alerts.csv.gz')
    x['label']=x.measurement_id.map(a.drop_duplicates('diaSourceId').set_index('diaSourceId').designation)
    b,t,c=inputs(p)
    x['cluster']=t.loc[x.group,'cluster'].to_numpy()
    x=x.dropna(subset=['label'])
    x[['measurement_id','group','cluster','label']].to_csv(p/'published.csv',index=False)
    print('reported Rubin',len(x),'groups',x.group.nunique(),'names',x.label.nunique(),flush=True)
    if not (p/'observations.csv.gz').exists():return
    w=w.assign(mjd=Time(w.obsTime.tolist(),scale='utc').mjd)
    y=pd.read_csv(p/'observations.csv.gz')
    g=pd.read_csv(ROOT/'dad'/'reported.csv').rename(columns={'name':'designation'})
    z=pd.concat([overlaps(y,w,y.objectid),overlaps(y,g,y.objectid,.007,1.1)],ignore_index=True)
    z.to_csv(p/'archival.csv',index=False)
    print('archival',len(z),z.name.value_counts().head(7).to_dict(),flush=True)
    k=pd.read_csv(p/'tagged.csv.gz')
    h=k[k.D.isna()&k.R.isna()]
    use=h.rubin.isin(x.group)|h.id.isin(z.id)
    print('otherwise untagged',len(h),'reported overlap',sum(use),flush=True)
    if (p/'hits.csv').exists():
        hits=pd.read_csv(p/'hits.csv')
        m=hits[hits.control==0].copy()
        m['prior']=m.trial.isin(h[use].trial)
        print(m[['trial','id','sep','scaled','gap','prior']].round(3).head(10).to_string(index=False))
if __name__=='__main__':
    for label in sys.argv[1:]:reject(label)
