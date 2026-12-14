"""Examine repeat use of Subaru measurements among near-date links."""
from sky import DATA,vec,norm,AS,lonlat,rows
from survivors import candidate,candidates
from survivor_refs import score
from pixels import project
import pandas as pd,numpy as np

def run():
    allobs=rows()
    t09=allobs[allobs['code']==b'T09']
    given={}
    measurements=[]
    for seed in candidates('wide'):
        g,x,st=candidate('wide',seed)
        h=x[x['code']==b'T09']
        details=[]
        for label in np.unique(h['name']):
            name=label.decode().strip()
            a=h[h['name']==label]
            origin=lonlat(vec(a['ra'],a['dec']).mean(axis=0))
            t=a['mjd'].mean()
            b=t09[abs(t09['mjd']-t)<.5]
            other=b[norm(vec(b['ra'],b['dec'])-vec(*origin))*AS<.55]
            if name not in given:
                given[name]=(origin,t)
            extra=other[~np.isin(other['line'],a['line'])]
            worst=0.
            if len(extra):
                co,_,_=g.predict(extra['mjd'],'T09')
                worst=np.max(norm(vec(*co.T)-vec(extra['ra'],extra['dec']))*AS)
            measurements.append(dict(seed=seed,label=name,n=len(a),other=len(extra),worst=worst,mjd=t,ra=origin[0],dec=origin[1]))
            details.append((name,len(extra),round(worst,3)))
        print('seed',seed,'clusters',details,flush=True)
    d=pd.DataFrame(measurements)
    d.to_csv(DATA/'wide-clusters.csv',index=False)
    print('unique',len(given),'labels shared',d.label.value_counts().nlargest(6).to_dict(),flush=True)
    out=[]
    for name,(rd,t) in given.items():
        try:
            ref=score('t09-'+name,rd)
            out.append(dict(label=name,**ref))
            pd.DataFrame(out).to_csv(DATA/'wide-refs.csv',index=False)
            print('background',name,round(ref.get('score',np.nan),3),flush=True)
        except Exception as err:print('failed',name,repr(err)[:120])
    q=d.merge(pd.DataFrame(out),on='label',how='left')
    print(q.groupby('seed').agg(labels=('label','size'),extra=('other','sum'),worst=('worst','max'),
          max_score=('score','max'),min_score=('score','min')).round(3).to_string(),flush=True)
if __name__=='__main__':run()
