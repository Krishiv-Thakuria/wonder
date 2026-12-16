"""Reproduce the first 32-cadence audit and the independent seven-frame measurements."""
from k2_fourth import *
import shutil

def extra(t):
    b=pd.read_csv(tag/'fits.csv')
    return propagate(b[cols].to_numpy(),b.epoch.to_numpy(),t,spline()(t))[0]
def freeze_inputs():
    for name in ['values.npz','models.csv','times.csv','peaks.csv','reverse.csv','diag.csv']:
        shutil.copyfile(wide/name,tag/name)
    rows=[]
    for path in files(32):
        with np.load(path,allow_pickle=False) as d:
            rows.append(dict(index=int(d['index']),frame=str(d['filename']),digest=str(d['sha256']),
                         bjd=float(d['bjd']),tdb=float(d['tdb']),quality=int(d['quality'])))
    assert len(rows)==32
    pd.DataFrame(rows).to_csv(tag/'manifest.csv',index=False)
    pd.DataFrame(dict(index=keys()[32:],group=np.repeat(['B','C'],32))).to_csv(tag/'plan.csv',index=False)

def rerun(save=False):
    z,t,signal,wt=models(tag)
    rev=pd.read_csv(tag/'reverse.csv')
    print('forward,reverse over 5.5',len(z),len(rev),'over 7',sum(z.discovery_score>7),sum(rev.score>7))
    g=overlap(z,t,signal,wt)
    near=extra(t)[:1]
    h=overlap(z,t,signal,wt,near)
    print('overlap before fourth orbit',sum(g.affected.head(12)>0),'after',sum(h.affected.head(12)>0))
    print(h.head(12).round(3).to_string(index=False))
    if save:h.to_csv(tag/'remaining.csv',index=False)
    points=pd.read_csv(tag/'centers.csv')
    pred=extra(points.t.to_numpy())
    err=norm(pred-vec(points.ra,points.dec))*AS
    rms=np.sqrt((err**2).mean(axis=1))
    assert np.allclose(pd.read_csv(tag/'fits.csv').rms,rms,atol=.0001)
    print('fourth RMS',rms)
    a=pd.read_csv(arc/'check.csv')
    assert set(a['index'])==set(pd.read_csv(arc/'holdout.csv')['index'])
    assert not set(a['index'])&set(pd.read_csv(arc/'times.csv')['index'])
    for key,d in a.groupby(['trial','model']):
        v=d.weight.to_numpy()
        z=d.response.to_numpy().clip(-5,5)
        print(key,'n',sum(v>.01),'score',round(float(z@v/max(norm(v),.00001)),4))
    return h

if __name__=='__main__':
    if '--freeze' in sys.argv:freeze_inputs()
    rerun('--freeze' in sys.argv)
