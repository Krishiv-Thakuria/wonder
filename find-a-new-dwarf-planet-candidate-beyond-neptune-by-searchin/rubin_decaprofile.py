"""Constrain two-night Rubin associations even where the free solution is unbound."""
from rubin_decaverify import *
from canfind_profile import profile
import time

def input_set():
    t=pd.read_csv(w/'fits.csv').sort_values('days')
    a=pd.read_csv(w/'alerts.csv.gz')
    return t,a

def stationary():
    t,a=input_set()
    order=pd.unique(t[['start','end']].to_numpy().ravel())
    x=a.groupby('cluster')[['ra','dec','V','utc']].mean().loc[order].reset_index()
    x['id']=x.cluster
    parts=[]
    for j in range(0,len(x),36):
        if stop():return
        b=x.iloc[j:j+36]
        f=w/('fixed-'+hashlib.sha256(b.to_csv(index=False).encode()).hexdigest()[:12]+'.csv')
        live=not f.exists()
        q=proximity(b,retrieve(b,f))
        parts.append(q)
        y=pd.concat(parts,ignore_index=True)
        print('centers',len(y),'coincident',sum(y.coincidence),flush=True)
        y.to_csv(w/'stationary.csv',index=False)
        if live and j+36<len(x):time.sleep(95)

def bounds():
    t,a=input_set()
    rows=[]
    for r in t[t.days<196].itertuples():
        if stop():return
        x=a[a.cluster.isin([r.start,r.end])].sort_values('mjd')
        # Keep the number of data points x orbit hypotheses bounded.
        s=profile(x,nr=min(1860,43000//len(x)),nv=23,site='X05')
        if not len(s):continue
        b=s[s.delta<12]
        z=s.iloc[0]
        p=chi2.sf(z.chi,2*len(x)-4)
        if p<.0001:continue
        rows.append(dict(trial=r.trial,start=r.start,end=r.end,days=r.days,n=len(x),V=x.V.median(),
            Hmin=b.H.min(),Hmax=b.H.max(),p=p,count=len(b),**z.to_dict()))
        if b.H.min()<7.25:
            b.iloc[np.linspace(0,len(b)-1,min(1024,len(b)),dtype=int)].to_csv(w/f'profile-{r.trial}.csv.gz',index=False)
        print(r.trial,len(x),round(r.days,1),round(z.rms,4),round(b.H.min(),3),round(b.H.max(),3),flush=True)
    pd.DataFrame(rows).to_csv(w/'bounds.csv',index=False)
if __name__=='__main__':
    import sys
    if '--centers' in sys.argv:stationary()
    else:bounds()
