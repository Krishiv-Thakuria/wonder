"""Require a second Rubin epoch to support each proposed Subaru association."""
from daily_rubin import *
from dad_validate import Rapid,matrices
from sky import basis
from orbit import Fit
from pathlib import Path
import itertools

out=Path('measurements')


def freeze():
    z=pd.read_csv(folder/'rubin-pairs.csv')
    p=pd.read_csv(folder/'rubin-pool.csv.gz')
    q=z.merge(p[['ra','dec','id','origin']],on='id',validate='many_to_one')
    q.to_csv(out/'daily-links.csv',index=False)
    d,lookup=newrows()
    a=[]
    for x in d.itertuples():
        for r in lookup[x.name]:
            a.append(dict(name=x.name,id='T'+str(r['line']),code=x.code,mjd=r['mjd'],ra=r['ra'],dec=r['dec'],
                mag=r['mag'],band=r['band'].decode(),sep=x.sep,signif=x.signif,best=x.best,rmin=x.rmin,rmax=x.rmax))
    pd.DataFrame(a).to_csv(out/'daily-tracks.csv',index=False)


def test():
    m=pd.read_csv(out/'daily-tracks.csv')
    d=pd.read_csv(out/'daily-links.csv')
    f=Rapid(5.,'daily')
    print('tracks',m.name.nunique(),'measurements',len(m),'within 60 arcsec of catalog',m[m.sep<=60].name.nunique())
    print('Apr 2026',m[m.mjd.astype(int)==61150].name.nunique(),'links',len(d),'groups',d.name.nunique())
    rows=[]
    for name,a in d.groupby('name'):
        u=m[m.name==name]
        x=pd.concat([u[['id','code','mjd','ra','dec']],a[['id','mjd','ra','dec']].assign(code='X05')],ignore_index=True)
        x['mag']=np.r_[u.mag,a.V]
        b,weights=matrices(x)
        weights[:len(u)]=1./.105
        weights[len(u):]=1./.15
        t=x.mjd.values
        seeds=a[cols].to_numpy()
        tests=0
        for i,j in itertools.combinations(range(len(a)),2):
            if abs(t[len(u)+i]-t[len(u)+j])<.001:continue
            tests+=1
            idx=np.r_[np.arange(len(u)),len(u)+i,len(u)+j]
            for k in [i,j]:
                y=np.ascontiguousarray(seeds[k])
                epoch=a.epoch.iloc[k]
                try:state,res=f.fit(y,epoch,b[idx],len(idx),weights[idx])
                except (ValueError,np.linalg.LinAlgError):continue
                if not (np.max(res)<.45 and np.mean(res**2)<.18**2):continue
                e=elements(state)
                if e['a']<0 or e['r']<26 or e['q']<8:continue
                h=x.iloc[idx].copy()
                g=Fit(h.mjd.values,h.code.values.astype('S3'),h.ra.values,h.dec.values,1/weights[idx],
                      epoch=epoch).solve(state)
                if g.rms>.18 or np.max(norm(g.res))>.45:continue
                e=elements(g.state)
                if e['a']<=0 or e['r']<26 or e['q']<8:continue
                row=dict(name=name,first=a.id.iloc[i],second=a.id.iloc[j],rms=g.rms,r=e['r'],q=e['q'],inc=e['inc'],
                         H=a.mag.iloc[0]-10*np.log10(e['r']),dates=h.mjd.astype(int).nunique(),epoch=g.epoch,**dict(zip(cols,g.state)))
                rows.append(row)
                break
        print(name,'pair proposals',len(a),'days',a.day.nunique(),'tests',tests,'passing',sum(r['name']==name for r in rows),flush=True)
    if rows:
        y=pd.DataFrame(rows)
        print(y[['name','first','second','rms','r','H','dates']].round(3).to_string(index=False)[:1200])
        folder.mkdir(exist_ok=True,parents=True)
        y.to_csv(folder/'triple.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    test()
