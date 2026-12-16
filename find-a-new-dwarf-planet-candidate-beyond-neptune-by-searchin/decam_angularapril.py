"""Compare two April exposures with the June-only family and the joint orbit."""
from decam_angulararc import *
from canfind_identify import compare
from contextlib import redirect_stdout
import io
def examine(w,p,ex):
    t=pd.read_csv(w/'slow'/'plan.csv').sort_values('mjd')
    a=pd.read_csv(w/'slow'/'other.csv.gz')
    s=pd.read_csv(w/'slow'/'family-0.csv')
    with redirect_stdout(io.StringIO()):old,f,y=compare(p)
    d=ex[(ex.mjd>56383)&(ex.mjd<56386)].copy()
    d['mid']=d.mjd+d.exptime/172800.
    q=f.predict(d.mid.to_numpy(),'W84')[0]
    d['sep']=AS*norm(vec(*q.T)-vec(d.ra,d.dec))/3600.
    print('predicted coverage',d.nsmallest(3,'sep')[['expnum','mid','sep','depth95']])
    frames=[]
    for r in t.itertuples():
        b=a[abs(a.mjd-r.mjd)<.0001+a.deltamjd*.7].copy()
        v=vec(b.ra,b.dec)
        h=np.array([r.mid])
        obs=observer(h,'W84')
        u=predict(s[statecols].to_numpy(),tdb(h)-s.epoch.iloc[0],obs)[0][:,0]
        z,c,_=f.predict(h,'W84')
        print('exp',r.expnum,len(b),'predicted',z[0],'major',np.sqrt(np.linalg.eigvalsh(c)[0,1]))
        b['joint']=AS*norm(v-vec(*z.T))
        b['family']=np.inf if not len(b) else AS*cKDTree(u).query(v)[0]
        b['expnum']=r.expnum
        print('nearest',b.joint.min(),'family min',b.family.min(),'within 1"',sum(b.family<1.))
        frames.append(b)
    return pd.concat(frames)
if __name__=='__main__':
    w=work/'1010'
    x=examine(w,w/'match-2026-EZ132'/'1',all_visits())
    d=x[(x.joint<6)|(x.family<1.3)].drop_duplicates('id')
    print(d.head(8).round(4).to_string(index=False))
    if 0<len(d)<150 and d.ndet.sum()<1700:measure(d,w/'slow')
