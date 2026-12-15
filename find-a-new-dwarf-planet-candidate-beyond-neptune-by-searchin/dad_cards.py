"""Prior checks against OpenRSI Astronomy's CC BY 4.0 DECam candidate cards."""
from dad_tracks import base,sample,np,pd
from sky import AS,MU,C,vec,unit,norm,AU,DAY0,EQ2ECL,observer,kernel,drift,tdb
from survey_api import ROOT
import requests,time,argparse

revision='8a4843a7ce89b6bf69aca327899eda2b490d9e92'
url='https://huggingface.co/datasets/huangzs/decam-tno-candidates/resolve/'+revision+'/'


def get(name):
    w=base/'cards'
    w.mkdir(exist_ok=True,parents=True)
    p=w/('candidates.csv' if not name else name+'.csv')
    if not p.exists():
        key='candidates.csv' if not name else 'bodies/'+name+'/positions.csv'
        res=requests.get(url+key,timeout=(15,50))
        res.raise_for_status()
        if not res.content.startswith((b'id,',b'site,')):raise ValueError('unexpected table')
        p.write_bytes(res.content)
        time.sleep(2.5)
    return pd.read_csv(p,low_memory=False)


def approx(d):
    h=get('')
    h=h[h.orbit_complete&(h.e<1)&(h.a_au>0)].copy().reset_index(drop=True)
    t=h.epoch_mjd_tdb.values
    n,i,w,theta=np.deg2rad(h[['node_deg','i_deg','argperi_deg','true_anomaly_deg']].values.T)
    c,s=np.cos,np.sin
    P=np.column_stack([c(n),s(n),np.zeros_like(n)])
    Q=np.column_stack([-s(n)*c(i),c(n)*c(i),s(i)])
    p=(P*c(w)[:,None]+Q*s(w)[:,None])@EQ2ECL
    q=(-P*s(w)[:,None]+Q*c(w)[:,None])@EQ2ECL
    e=h.e.values
    sl=h.a_au.values*(1-e**2)
    pos=(p*c(theta)[:,None]+q*s(theta)[:,None])*(sl/(1+e*c(theta)))[:,None]
    vel=(q*(e+c(theta))[:,None]-p*s(theta)[:,None])*np.sqrt(MU/sl)[:,None]
    state=np.column_stack([pos,vel])
    x,v=kernel()[0,10].compute_and_differentiate(DAY0,t)
    obs=observer(d.mjd.values,'W84')
    data=[]
    for j in range(0,len(d),48):
        u=d.iloc[j:j+48]
        delta=tdb(u.mjd.values)[:,None]-t
        dt=delta
        for _ in range(3):
            pred=drift(state,dt,MU)+(x.T+v.T*dt[:,:,None])/AU-obs[j:j+48,None,:]
            dt=delta-norm(pred)/C
        sep=AS*norm(unit(pred)-vec(u.ra,u.dec)[:,None,:])
        for row,k in zip(*np.where(sep<150)):
            a=u.iloc[row]
            r=h.iloc[k]
            data.append(dict(key=a.key,movid=a.movid,card=r.id,sep=sep[row,k],H=r.H,nights=r.nights,
                             evidence=r.evidence))
    return pd.DataFrame(data).sort_values('sep')


def run(limit):
    d=sample()
    a=approx(pd.read_csv(base/'tracks.csv'))
    print('candidate associations',len(a),'visits',a.movid.nunique(),flush=True)
    a.to_csv(base/'hf-near.csv',index=False)
    print(a[['movid','card','sep','H','nights']].head(16).round(3).to_string(index=False),flush=True)
    results=[]
    for card in a.card.unique()[:limit]:
        if (ROOT/'halt').exists() or (base/'stop').exists():break
        try:r=get(card)
        except requests.RequestException as exc:
            print('problem',card,repr(exc)[:120],flush=True)
            if getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):break
            continue
        z=d[d.key.isin(a[a.card==card].key)]
        for w in r[r.site=='W84'].itertuples():
            for j in np.flatnonzero(abs(z.mjd-w.mjd_utc)*86400<15):
                u=z.iloc[j]
                sep=AS*norm(vec(u.ra,u.dec)-vec(w.ra,w.dec))
                if sep>1.5:continue
                results.append(dict(movid=u.movid,key=u.key,expid=u.expid,card=card,sep=sep,
                        seconds=(u.mjd-w.mjd_utc)*86400,mjd=u.mjd,ra=u.ra,dec=u.dec))
        if results:pd.DataFrame(results).to_csv(base/'hf-matches.csv',index=False)
        print('checked',card,'matches',len(results),flush=True)
    if results:
        y=pd.DataFrame(results)
        print(y.groupby(['movid','card']).sep.agg(['size','max']).round(4).to_string(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=80)
    run(p.parse_args().limit)
