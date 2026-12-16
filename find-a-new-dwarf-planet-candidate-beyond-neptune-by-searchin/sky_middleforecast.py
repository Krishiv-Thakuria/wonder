"""Reproduce the independent NSC tests for the 54 residual mixed orbits."""
from sky_middledates import *
from sky_middleprior import dest
from south_fifth import Fit,statecols,norm,vec,AS,chi2,compare
from decam_colorid import measure as getpoints
from decam_colortest import timed
from pathlib import Path
import tempfile,shutil,sys
out=dest/'extra'
blocks=['unused','fainter']

def candidate(p,ex,live=False):
    x=pd.read_csv(p/'refit.csv').set_index('trial').loc[2832]
    s=pd.read_csv(p/'seeds.csv')
    d=pd.read_csv(p/'near.csv').nsmallest(1,'err')
    assert d.trial.item()==2832 and d.id.item()=='99031_11454'
    u=s[s.id.isin(x.ids.split())].sort_values('mjd')
    z=getpoints(d,p) if live else pd.read_csv(p/'measure.csv.gz')
    t=timed(z[z.exposure.isin(ex.exposure)],ex)
    assert t.objectid.item()==d.id.item() and t.expnum.item()==233496
    def solve(b):
        f=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,b.sigma,epoch=x.epoch,limits=(55000.,62000.))
        return f.solve(x[statecols].to_numpy(float))
    f=solve(u)
    a,c,_=f.predict(t.mjd,'W84')
    e=AS*norm(vec(*a.T)-vec(t.ra,t.dec))
    print('at true epoch',e,'major axis',np.sqrt(np.linalg.eigvalsh(c)[:,1]),'V difference',t.V.item()-u.V.median())
    w=pd.concat([u,t.assign(sigma=t.sig,code='W84')],ignore_index=True)
    h=solve(w)
    print('joint',h.rms,h.chi2,chi2.sf(h.chi2,len(w)*2-6))
    assert 3.<e.item()<3.01 and h.chi2>180.

def freeze():
    out.mkdir(exist_ok=True)
    q=all_visits()
    keep={233496}
    for label in blocks:
        p=folder/label
        a=out/label
        a.mkdir(exist_ok=True)
        d=pd.read_csv(p/'plan.csv')
        keep.update(d.expnum)
        for f in p.glob('unused-*.csv.gz'):shutil.copyfile(f,a/f.name)
        if label=='fainter':shutil.copyfile(p/'measure.csv.gz',a/'measure.csv.gz')
        else:shutil.copyfile(p/'raw.csv',out/'raw.csv')
    q[q.expnum.isin(keep)].to_csv(out/'camera.csv',index=False)

def repeat(p):
    ex=pd.read_csv(p/'camera.csv')
    print('test exposures',ex.expnum.nunique()-1)
    seen=set()
    for label,n,m,k in zip(blocks,[40,14],[319,126],[24,8]):
        a=p/label
        shutil.copyfile(p/'raw.csv',a/'raw.csv')
        run(a,label=='fainter',ex)
        d=pd.read_csv(a/'plan.csv')
        b=pd.read_csv(a/'refit.csv')
        assert len(b)==n and d.trial.nunique()==k and len(d)==m and not set(b.trial)&seen
        seen.update(b.trial)
        cuts=[]
        for j in range(0,len(d),57):
            o=pd.read_csv(a/f'unused-{j}.csv.gz')
            cuts.append(compare(d.iloc[j:j+57],o))
        z=pd.concat(cuts,ignore_index=True).sort_values('sig')
        z.to_csv(a/'near.csv',index=False)
        print('dates',len(d),'within 23 arcsec',len(z),'min arcsec',z.err.min(),'min scaled',z.sig.min())
        assert z.sig.min()>4
    candidate(p/'fainter',ex)

if __name__=='__main__':
    if '--live' in sys.argv:
        for label in blocks:
            p=folder/label
            p.mkdir(exist_ok=True)
            if not (p/'refit.csv').exists():run(p,label=='fainter')
            check_all(p)
        candidate(p,all_visits(),True)
        freeze()
    if '--freeze' in sys.argv:freeze()
    with tempfile.TemporaryDirectory() as tmp:
        repeat(shutil.copytree(out,Path(tmp)/'extra'))
