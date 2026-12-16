"""Four rejected apparent 2026 returns of the W84 2015 object."""
from decam_junealerts import test,home
from decam_juneforecast import packet
from decam_junesearch import AS,norm,vec,pd,np,sys
from pathlib import Path
import shutil
folder=Path('measurements/june-veto')
def freeze():
    folder.mkdir(exist_ok=True)
    a=pd.read_csv(home/'early-background.csv')
    v=pd.read_csv(home/'early-pairs.csv')
    u=pd.read_csv(home/'early-fits.csv')
    q=v[v.seed.isin(u.seed)&v.other.isin(u.other)]
    assert len(q)==4
    q.to_csv(folder/'starts.csv',index=False)
    a[['id','measurement_id','oid','ra','dec','band','mjd','visit','detector','psfflux','psffluxerr',
       'raerr','decerr','reliability','templateflux','V','sig','code']].to_csv(folder/'alerts.csv',index=False)
    b=pd.read_csv(home/'early-ps1.csv')
    b[['objID','raMean','decMean','epochMean','nDetections','rMeanPSFMag','iMeanPSFMag','seed']].to_csv(folder/'static.csv',index=False)
def replay():
    d=pd.read_csv(folder/'alerts.csv')
    a=pd.read_csv(packet/'may.csv').assign(code='W84')
    b=pd.read_csv(packet/'centroids.csv')
    c=pd.read_csv(packet/'g5.csv').iloc[[-1]].assign(sig=.25)
    x=pd.concat([a,b,c],ignore_index=True)
    assert x.mjd.is_unique and len(x)==14 and (x.code=='W84').all()
    assert len(d)==8 and d.measurement_id.is_unique and (d.code=='X05').all()
    assert (d.id=='R'+d.measurement_id.astype(str)).all()
    q=pd.read_csv(folder/'starts.csv')
    u=test(x,d,q)
    assert len(u)==4 and (u.q>26.).all() and u.rms.min()<.16
    print(u[['seed','other','V1','V2','H','q','r','chi','rms']].round(4).to_string(index=False))
    ps=pd.read_csv(folder/'static.csv')
    v=ps.merge(d,left_on='seed',right_on='id',validate='many_to_one')
    v['gap']=AS*norm(vec(v.ra,v.dec)-vec(v.raMean,v.decMean))
    v['ratio']=v.templateflux/v.psfflux
    z=v.sort_values('gap').drop_duplicates('seed')
    assert len(z)==8 and z.objID.is_unique
    assert z.nDetections.min()>=22 and z.gap.max()<.37 and z.ratio.min()>4.6
    print(z[['seed','objID','nDetections','gap','ratio']].round(4).to_string(index=False))
    if '--freeze' in sys.argv:u.to_csv(folder/'refits.csv',index=False)
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay()
