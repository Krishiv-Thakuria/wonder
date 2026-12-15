"""Predict the omitted alerts and profile the absolute magnitude of ab1034."""
from daily_1034 import *
from sky import kernel,AU,DAY0,tdb,unit,dot
from known import Catalog
from exchange_background import center


def refine(g,x,s):
    p,c,rho=g.predict(s.utc.values,'X05')
    err=AS*norm(vec(s.ra,s.dec)-vec(*p.T))
    extra=~s.id.isin(ids)
    assert s.visit.nunique()==len(s)
    print('additional',sum(extra),'dates',s[extra].utc.astype(int).nunique(),'RMS',np.sqrt(np.mean(err[extra]**2)),
              'maximum',max(err[extra]),flush=True)
    print('new date',sum(s.utc.astype(int)==61095),'maximum',max(err[s.utc.astype(int)==61095]),flush=True)
    t=x[x.code=='T09'][['id','ra','dec','mjd','code','mag']].copy()
    a=pd.concat([s[['id','ra','dec','utc','mag']].rename(columns={'utc':'mjd'}).assign(code='X05'),t],ignore_index=True)
    a['V']=np.r_[s.V,t.mag+.32]
    y=Fit(a.mjd.values,a.code.values.astype('S3'),a.ra.values,a.dec.values,np.where(a.code=='X05',.15,.105),
        epoch=g.epoch,limits=(51000,62500)).solve(g.state)
    print('joined',len(a),'span',np.ptp(a.mjd),'rms',y.rms,'max',norm(y.res).max(),'chi2',y.chi2,flush=True)
    print({k:round(float(v),5) for k,v in elements(y.state).items()},flush=True)
    # The apparent distances include the light travel time to each station.
    pred,cov,delta=y.predict(a.mjd.values,a.code.values.astype('S3'))
    sun=kernel()[0,10].compute(DAY0,tdb(a.mjd.values)).T/AU
    pos=vec(*pred.T)*delta[:,None]+y.obs
    r=norm(pos-sun)
    phase=np.rad2deg(np.arccos(np.clip(dot(unit(sun-pos),unit(y.obs-pos)),-1,1)))
    hv=a.V-5*np.log10(r*delta)-.14*phase
    print('H by date',hv.groupby(a.mjd.astype(int)).median().round(3).to_dict())
    h=hv.median()
    print('H',h,'size',1329/np.sqrt([.04,.12,.25])*10**(-h/5),'required albedo at 400',(1329*10**(-h/5)/400)**2)
    cat=Catalog()
    for day,v in a.groupby(a.mjd.astype(int)):
        q=v.iloc[0]
        print('nearest',day,cat.near(q.mjd,q.code,q.ra,q.dec,1),flush=True)
    # The second cutout gives an ambiguous free-centroid result.
    u=a[a.id!=ids[1]]
    z=Fit(u.mjd.values,u.code.values.astype('S3'),u.ra.values,u.dec.values,np.where(u.code=='X05',.15,.105),
        epoch=y.epoch).solve(y.state)
    print('without second stamp RMS',z.rms,'r',elements(z.state)['r'])
    return y,a


def stamps():
    for k in ids:
        row=center(k[1:],'Difference')
        print(k,'center pixels',round(row['x'],2),round(row['y'],2),'width',round(row['width'],2),
              'amplitude',round(row['amplitude'],2),'residual scale',round(row['resid'],2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--images',action='store_true')
    a=p.parse_args()
    path=out/'daily-1034.csv'
    if a.freeze:
        d=pd.read_csv(folder/'other1034.csv')
        s=d[d.sep<1].sort_values('utc')
        s.to_csv(path,index=False)
    g,x=model()
    y,m=refine(g,x,pd.read_csv(path))
    if a.images:stamps()
