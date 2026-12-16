"""Replay the two-season Kitt Peak hypothesis and test all the close 2017 sources."""
from decam_kitt import *
from decam_angulargraph import points
import argparse,shutil
from pathlib import Path
save=Path('measurements')/'kitt-link'

def freeze():
    save.mkdir(parents=True,exist_ok=True)
    w=p/'mb'
    ex=all_visits()
    ids=pd.read_csv(p/'motion.csv').measid
    raw=pd.concat([pd.read_csv(f) for f in [p.parent/'measure.csv.gz',p.parent/'pairs'/'measure.csv.gz'] if f.exists()]).drop_duplicates('measid')
    raw=raw[raw.measid.isin(ids)]
    assert len(raw)==19
    raw.to_csv(save/'seed.csv.gz',index=False)
    used=set(raw.exposure)
    for j in range(6):
        f=w/f'image-{j}.csv.gz'
        shutil.copyfile(f,save/f.name)
        used.update(pd.read_csv(f).exposure)
    a=pd.read_csv(w/'visits.csv')
    used.update(a[a.mid>57000].exposure)
    d=pd.read_csv(p/'visits.csv')
    used.update(d[d.night==56460].exposure)
    t=pd.read_csv(w/'measure.csv.gz')
    used.update(t.exposure)
    t.to_csv(save/'comparison.csv.gz',index=False)
    ex[ex.exposure.isin(used)].to_csv(save/'visits.csv',index=False)
    y=pd.read_csv(p/'itf.csv',dtype={'code':str})
    y[y.name.str.strip()=='MB39020'][['mjd','ra','dec','code','name','mag']].to_csv(save/'mb39020.csv',index=False)
    shutil.copyfile(p/'priorfits.csv',save/'start.csv')

def model_input():
    ex=pd.read_csv(save/'visits.csv')
    x=timed(pd.read_csv(save/'seed.csv.gz'),ex).assign(code='W84')
    y=pd.read_csv(save/'mb39020.csv',dtype={'code':str}).assign(sig=.27)
    z=pd.concat([x,y],ignore_index=True)
    assert x.expnum.is_unique and len(x)==19 and len(y)==2
    r=pd.read_csv(save/'start.csv').iloc[0]
    f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,z.sig,epoch=tdb(x.mjd.to_numpy()).mean(),limits=(51000.,63000.)).solve(r[statecols].to_numpy(float))
    print('initial',len(z),f.rms,'chi',f.chi2,np.round([elements(f.state)[k] for k in ('a','q','e','r','inc')],5))
    frames=[pd.read_csv(save/f"image-{j}.csv.gz") for j in range(1,6)]
    a=pd.concat([t for t in frames if len(t)],ignore_index=True)
    a=timed(a,ex).assign(code='W84')
    b=timed(pd.read_csv(save/'image-0.csv.gz'),ex).assign(code='W84')
    assert a.measid.is_unique and b.measid.is_unique and a.mjd.min()-x.mjd.max()>2.
    print('other visits',sum((ex.mjd-.6).astype(int)==56460),len(a),len(b))
    return f,z,a,b,ex

def add(f,z,y):
    d=pd.concat([z,y],ignore_index=True)
    return Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,d.sig,epoch=f.epoch,limits=(51900.,58200.)).solve(f.state)

def june(f,z,a):
    q=check_dates(f,z,a)
    h=q[q.objectid=='149201_19430']
    assert len(h)==2
    g=add(f,z,h)
    print('common orbit chi',g.chi2,'RMS',g.rms,'worst',max(norm(g.res)))
    x=pd.concat([z[z.code=='W84'],h],ignore_index=True)
    s=constrained(x,26.,155.,840,29)
    print('June only',s[s.delta<9][['r','H','rms','max','chi']].agg(['min','max']).round(5))
    return h

def later(f,z,b,extra,ex):
    # Fit every individual entry consistent within four combined units
    # and require another source on a different physical night.
    a=distance(f,b)
    near=a[a.score<4]
    print('2017 count',len(b),'trials',len(near),flush=True)
    matches=set()
    bound=0
    best=np.inf
    for i,t in near.iterrows():
        g=add(f,z,b.loc[[i]])
        if elements(g.state)['e']>=1.:continue
        bound+=1
        other=b[(abs(b.mjd-t.mjd)>.55)&(b.objectid!=t.objectid)]
        q=distance(g,other)
        best=min(best,distance(g,extra).sep.min())
        for j in q.index[q.score<4.]:
            matches.add(tuple(sorted((i,j))))
            print('suggestion',t.objectid,b.loc[j,'objectid'],'ratio',q.loc[j,'score'])
    print('bound',bound,'minimum June separation',best,'pairs',len(matches))
    assert len(matches)==1
    v=b.loc[list(next(iter(matches)))]
    g=add(f,z,v)
    print('paired',g.rms,g.chi2,'V',v.V.to_list(),'June misses',distance(g,extra).sep.to_list())
    h=timed(pd.read_csv(save/'comparison.csv.gz'),ex)
    assert set(v.measid)<=set(h.measid)
    for k,d in h.groupby('objectid'):
        if len(d)<2:continue
        u=vec(d.ra,d.dec)
        sep=AS*norm(u[:,None]-u)
        rd=g.predict(d.mjd.to_numpy(),'W84')[0]
        miss=AS*norm(vec(*rd.T)-u)
        print(k,len(d),'span',np.ptp(d.mjd.to_numpy()),'maximum pair separation',sep.max(),'worst predicted miss',miss.max())
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    opt=ap.parse_args()
    if opt.freeze:freeze()
    f,z,a,b,ex=model_input()
    later(f,z,b,june(f,z,a),ex)
