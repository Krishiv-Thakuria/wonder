"""Use first-night motion and two pairs of earlier pixels to freeze a new forecast."""
from decam_endpointtrace import *
def paths(w):
    s=pd.read_csv(w/'other'/'top.csv')
    s=s[s.weak>2.34].sort_values('r').groupby('r').first().reset_index()
    return s
def plan(w):
    s=paths(w)
    a=pd.read_csv(w/'pixels.csv')
    d=a[(a.night.isin([58722,58723,58752,58753,58754]))&(a.dDec>.5)].copy()
    t=d.mid.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    m=unit(u.mean(axis=0))
    d['pra'],d['pdec']=lonlat(m)
    d['spread']=np.max(AS*norm(u-m),axis=0)
    d=d.dropna(subset=['md5sum'])
    a=d[d.night==58753].nlargest(11,'depth95')
    first=[891177,891452,891178,891179,891561]
    nums=first+a.expnum.tolist()[:4]+[899120,899121,898282]+a.expnum.tolist()[4:]
    q=d.set_index('expnum').loc[nums].reset_index()
    assert q.expnum.is_unique
    return q
def retrieve(w):
    p=w/'forecast'
    p.mkdir(exist_ok=True)
    q=plan(w)
    q.to_csv(p/'plan.csv',index=False)
    print(q[['expnum','night','depth95','pra','pdec','spread']].round(5).to_string(index=False),flush=True)
    bad=0
    for r in q.itertuples():
        if (p/f'{r.expnum}.fits').exists():continue
        if (p/'stop').exists() or (ROOT/'halt').exists():return
        try:
            read(r,p,3)
            bad=0
        except (requests.RequestException,ValueError) as e:
            print(str(e)[:100],flush=True)
            bad+=1
            if bad>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(77+bad*30)
if __name__=='__main__':retrieve(area/'4'/'106231_13010'/'broad')
