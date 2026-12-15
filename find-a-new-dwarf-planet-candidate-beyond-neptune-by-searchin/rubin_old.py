"""Test the full night of each possible pre-2025 hit for two short Rubin solutions."""
from rubin_twoyear import *
from dad_four import augment,matrices,Rapid,rows


def test(i,live):
    name='field'+str(i)
    if live:
        precover(name,root,retain=6000)
        v=pd.read_csv(root/(name+'-precovery.csv'))
        x=v[v.distance<5]
        p=pd.DataFrame(columns=['id','mjd','ra','dec','code','mag','name'])
        m,more=augment(rows(),p,x.row.values)
        m['visit']=-1
        for j,g in enumerate(sorted(set(more.values()))):
            m.loc[m.id.isin(['I'+str(n) for n in g]),'visit']=j
        assert min(m.visit)>=0
        m.to_csv(saved/(name+'-visits.csv'),index=False)
        x.to_csv(saved/(name+'-close.csv'),index=False)
    x=pd.read_csv(saved/(name+'-close.csv'))
    m=pd.read_csv(saved/(name+'-visits.csv'),dtype={'code':str,'name':str})
    a=pd.read_csv(saved/f'winter-{i}-positions.csv')
    b=pd.read_csv(saved/f'winter-{i}-fit.csv').iloc[0]
    fast=Rapid(12.,name)
    a['mjd'],a['code']=a.utc,'X05'
    rub,wt=matrices(a)
    results=[]
    for k,d in m.groupby('visit'):
        u,w=matrices(d)
        t=d.mjd.values
        z=vec(d.ra,d.dec)
        speed=AS*norm(z[-1]-z[0])/(max(.00001,np.ptp(t))*24.)
        ok=False
        rms=np.nan
        dist=np.nan
        try:
            state,res=fast.fit(b[cols].values.astype(float),b.epoch,np.r_[rub,u],len(a)+len(d),np.r_[wt,w])
            e=elements(state)
            rms=np.sqrt(np.mean(res**2))
            dist=e['r']
            ok=rms<.50 and res.max()<1.4 and e['a']>0 and e['q']>8 and e['r']>29
        except (ValueError,OverflowError,np.linalg.LinAlgError):pass
        results.append(dict(visit=k,tag=d.name.iloc[0],code=d.code.iloc[0],n=len(d),speed=speed,dist=dist,rms=rms,ok=ok))
    z=pd.DataFrame(results)
    print(name,'rows',len(x),'visits',len(z),'measurements',len(m),'fast',sum(z.speed>8),'single',sum(z.n==1),
          'fits',sum(z.ok),'smallest rms',z.rms.min(),flush=True)
    print(z.sort_values('rms').head(6).round(4).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    a=p.parse_args()
    for i in (37,38):test(i,a.live)
