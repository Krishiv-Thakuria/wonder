"""Retain whole observer-night groups when matching prior short arcs."""
import pandas as pd, numpy as np
from rubin_july import area,initial,rows,force,vec,AS,norm,basis
from sky import elements
from orbit import Fit
from pathlib import Path

def prepare(label):
    z=pd.read_csv(area/f'{label}-prior.csv',dtype={'name':str,'code':str},keep_default_na=False)
    s=rows()
    ix=np.searchsorted(s['line'],z.line)
    assert np.array_equal(s['line'][ix],z.line)
    keys=np.unique(s['name'][ix])
    raw=np.concatenate([a[np.isin(a['name'],keys)] for i in range(0,len(s),200000)
                        for a in [s[i:i+200000]]])
    v=pd.DataFrame(raw)
    for k in ('code','name','band'):v[k]=v[k].str.decode('ascii').str.strip()
    v['inside']=v.line.isin(z.line)
    assert v.inside.sum()==len(z)
    v=v.sort_values(['name','code','mjd'])
    v['track']=v.groupby(['name','code']).mjd.diff().fillna(30.).gt(.5).cumsum()
    v=v[v.groupby('track').inside.transform('sum')>=2]
    v.to_csv(area/f'{label}-complete.csv',index=False)
    return v

def arc(d,g,b):
    y=pd.concat([d[['utc','ra','dec']].assign(code='X05'),b[['mjd','ra','dec','code']].rename(columns={'mjd':'utc'})])
    sig=np.r_[np.repeat(.15,len(d)),np.repeat(.3,len(b))]
    f=Fit(y.utc,y.code,y.ra,y.dec,sig,epoch=g.epoch).solve(g.state)
    t=b.mjd.values
    u=vec(b.ra,b.dec)
    p=vec(*f.predict(t,b.code.values)[0].T)
    dq=AS*basis(u[0:1])[0,:2]
    dt=(t[-1]-t[0])*24
    obs=(u[-1]-u[0])@dq.T
    pred=(p[-1]-p[0])@dq.T
    e=elements(f.state)
    return dict(rms=f.rms,worst=norm(f.res).max(),r=e['r'],a=e['a'],span=dt,
                speed=norm(obs)/dt if dt>0 else np.nan,pred=norm(pred)/dt if dt>0 else np.nan,
                endgap=norm(obs-pred),first=norm(f.res[len(d)]))

def screen(v,d,g):
    z=[]
    for k,b in v.groupby('track',sort=False):
        m=b.mag[b.mag>0.]
        if len(m) and m.min()<=20.:continue
        t=b.mjd.to_numpy()
        dt=(t[-1]-t[0])*24.
        u=vec(b.ra,b.dec)
        if AS*norm(u[-1]-u[0])>10*dt+2.:continue
        rel=AS*(u-u[0])
        if dt>0 and max(norm(rel-np.outer((t-t[0])*24/dt,rel[-1])))>2.:continue
        z.append(k)
    print('groups',v.track.nunique(),'rows',len(v),'outside',sum(~v.inside),'eligible',len(z),flush=True)
    below=bound=failed=0
    for k,b in v[v.track.isin(z)].groupby('track'):
        try:r=arc(d,g,b)
        except (ValueError,np.linalg.LinAlgError):
            failed+=1
            continue
        if r['rms']<.5:
            below+=1
            bound+=int(r['a']>0)
            print('intact',k,b.name.iloc[0],r,flush=True)
    print('below 0.5',below,'bound among these',bound,'fit errors',failed,flush=True)
if __name__=='__main__':
    k='069-0-1'
    v=prepare(k)
    d,r=initial(k)
    screen(v,d,force(d,r))
