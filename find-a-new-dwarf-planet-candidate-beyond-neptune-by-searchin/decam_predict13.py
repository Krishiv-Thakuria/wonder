"""Record forecasts from the original season and a competing 2014 link."""
from decam_panfit import *
from pathlib import Path
import shutil
pack=Path('measurements')/'galactic-ps1'
def capture(directory,days):
    directory.mkdir(exist_ok=True,parents=True)
    (directory/'cuts').mkdir(exist_ok=True)
    a=pd.read_csv(where/'pan-plan.csv')
    subset=a[a.day.isin(days)].copy()
    included=[]
    for r in subset.itertuples():
        p=where/'cuts'/(r.key+'.gz')
        if not p.exists():continue
        included.append(r.key)
        shutil.copyfile(p,directory/'cuts'/p.name)
    subset[subset.key.isin(included)].to_csv(directory/'pan-plan.csv',index=False)
def forecast(g,f):
    u=pd.read_csv(where/'visits.csv')
    u=u[~u.mjd.astype(int).isin(training)].sort_values('mjd').drop_duplicates('mjd').copy()
    t=u.mjd.to_numpy()
    d=pd.DataFrame(dict(mjd=t,band=u['filter'].to_numpy()))
    for model,label in [(g,'short'),(f,'long')]:
        rd,cov,r=model.predict(t,'F51')
        d[label+'ra'],d[label+'dec']=rd.T
        d[label+'sig']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    d['sep']=AS*norm(vec(d.shortra,d.shortdec)-vec(d.longra,d.longdec))
    print('forecasts',d.groupby(d.mjd.astype(int)).head(1).round(6).to_string(index=False),flush=True)
    return d
def save():
    capture(pack,training)
    q,g,f=run(pack)
    q.to_csv(pack/'centroids.csv',index=False)
    p=forecast(g,f)
    p.to_csv(pack/'forecasts.csv',index=False)
    for model,label in [(g,'short'),(f,'long')]:
        np.savez(pack/(label+'.npz'),state=model.state,cov=model.cov,epoch=model.epoch)
def solution(label,path=pack):
    with np.load(path/(label+'.npz')) as data:
        f=Fit([56455.],'W84',[268.8],[-27.0],.12,epoch=float(data['epoch']),limits=(54800.,61650.))
        f.state=data['state']
        f.cov=data['cov']
    return f
if __name__=='__main__':save()
