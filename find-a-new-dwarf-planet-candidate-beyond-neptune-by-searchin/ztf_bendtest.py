"""Check every fourth night with individual detections and predict the rest of ZTF."""
from ztf_bendyears import *
def obtain_more(u):
    ids=sorted(set(u.id))
    assert all(re.fullmatch('ZTF[0-9]{2}[a-z]+',q) for q in ids)
    sql='SELECT '+names+' FROM ztf.detection AS d WHERE d.oid IN ('+','.join("'"+q+"'" for q in ids)+')'
    z=fetch(sql)
    z['V']=z.magpsf+z.fid.map({1:-.43,2:.32,3:.55})
    z.to_csv(home/'more.csv',index=False)
    return z
def test(base=home,live=True):
    d=pd.read_csv(base/'groups.csv.gz',low_memory=False)
    a=pd.read_csv(base/'full.csv').set_index('trial')
    b=pd.read_csv(base/'alerts.csv')
    z=pd.read_csv(base/'possible.csv')
    u=z[(z.rms<.51)&(z.r>28)]
    m=obtain_more(u) if live else pd.read_csv(base/'more.csv')
    print('additional alerts',len(m),m.candid.nunique(),m.oid.nunique(),flush=True)
    universe=Survey(d)
    rows=[]
    for k,r in u.iterrows():
        x=b[b.oid.isin(a.loc[r.trial].ids.split())]
        fourth=m[m.oid==r.id]
        if len(fourth)<2:continue
        w=pd.concat([x,fourth],ignore_index=True).drop_duplicates('candid').sort_values('mjd')
        f=Fit(w.mjd,'I41',w.ra,w.dec,.205,epoch=r.epoch,limits=(58000.,61650.)).solve(r[cols].to_numpy(float))
        e=elements(f.state)
        closest=np.nan
        v=universe.find(f.state[None,:],f.epoch,w.mjd) if e['e']<1. else None
        if v is not None:closest=v.miss.min()
        rows.append(dict(trial=r.trial,id=r.id,n=len(w),V=w.V.median(),rangeV=np.ptp(w.V),rms=f.rms,
            worst=norm(f.res).max(),next_visit=closest,epoch=r.epoch,**dict(zip(cols,f.state)),**e))
    y=pd.DataFrame(rows)
    if live:y.to_csv(home/'result.csv',index=False)
    print(y[['trial','id','rms','worst','r','q','e','rangeV','next_visit']].round(4).to_string(index=False))
    return y
if __name__=='__main__':test()
