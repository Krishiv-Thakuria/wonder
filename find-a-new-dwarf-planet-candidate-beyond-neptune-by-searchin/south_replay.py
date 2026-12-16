"""Replay asteroid propagation at the positions used for the mixed-survey tests."""
from south_matches import *
from pathlib import Path
import shutil,tempfile
from orbit import elements

packet=Path('measurements/local-foreground')
edge=Path('measurements/three-season-mixed')
wcase=area/'edges-clean'/'16'/'case-55'
fields=['label','epoch','a','e','i','omega','node','M','H']
def sample():
    d=pd.read_csv(edge/'verified.csv.gz')
    d=d[(d.q>10)&(d.e<1)&(d.rms<.34)&(d.maxerr<.73)]
    b=pd.read_csv(edge/'associations.csv.gz',dtype={'candid':str})
    ids=set(' '.join(d.ids).split())
    c=b[b.oid.isin(ids)]
    return d,c,ids|set(c.candid)
def export():
    packet.mkdir(exist_ok=True)
    shutil.copyfile(base/'targets.csv.gz',packet/'all-targets.csv.gz')
    d,c,ids=sample()
    ids.add('110621_16248')
    z=pd.concat([pd.read_csv(p,dtype={'id':str,'label':str,'code':str}) for p in base.glob('fine-*.csv')])
    a=z[z.id.isin(ids)&(z.arcsec<2.5)].sort_values('arcsec').drop_duplicates(['id','code','mjd'])
    a=a[~a.id.str.startswith('ZTF')].copy()
    t=[]
    for name,x in a.groupby('ref'):
        q=read(name)
        b=q[q.label.isin(x.label)]
        assert b.epoch.nunique()==1
        t.append(b[fields].assign(ref=name))
    pd.concat(t).to_csv(packet/'elements.csv',index=False)
    a[['id','code','mjd','ra','dec','V','label','arcsec','coarse']].to_csv(packet/'positions.csv',index=False)
    for name in ['positions','solutions','SP191']:
        shutil.copyfile(wcase/(name+'.csv'),packet/('case-'+name+'.csv'))
    print('exported',len(a),'positions',a.label.nunique(),'labels',flush=True)

def five():
    d=pd.read_csv(packet/'case-positions.csv')
    t=pd.read_csv(packet/'case-solutions.csv').set_index('omit')
    for skip in ['none']+d.id.to_list():
        x=d[d.id!=skip]
        y=d[d.id==skip]
        row=t.loc[skip]
        q=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sigma,epoch=row.epoch,limits=(55000.,62000.))
        f=q.solve(row[['x','y','z','vx','vy','vz']].to_numpy(float))
        assert abs(f.rms-row.rms)<.0002 and abs(elements(f.state)['r']-row.r)<.01
        if len(y):
            p=f.predict(y.mjd,y.code.to_numpy())[0]
            err=AS*norm(vec(*p.T)-vec(y.ra,y.dec))
            assert abs(err[0]-row['miss'])<.02
            print('omit',skip,'error',round(err[0],4),'formal',round(row.formal,4))
        else:print('full fit',round(f.rms,4),round(f.chi2,4),'range',round(elements(f.state)['r'],4))
    z=pd.read_csv(packet/'case-SP191.csv')
    assert z.label.iat[0]=='2019 SP191' and z.id.iat[0]=='110621_16248'
    y=d[d.id==z.id.iat[0]]
    np.testing.assert_allclose(z[['mjd','ra','dec']],y[['mjd','ra','dec']],rtol=0,atol=1.e-8)
    miss=AS*norm(vec(z.ra,z.dec)-vec(z.jplra,z.jpldec))
    print('Horizons',z.label.iat[0],round(miss[0],5))
    assert miss[0]<.08

def evaluate(a,c,d):
    for threshold in [.5,1.,1.5,2.]:
        g=a[a.gap<threshold].set_index('id')
        ids=set(g.index)
        z=c[c.candid.isin(ids)].copy()
        z['object']=z.candid.map(g.label)
        b=z.groupby('oid').agg(n=('candid','size'),k=('object','nunique'))
        # Require one and the same object to match the whole Palomar group.
        b=b[(b.n==c.groupby('oid').size().reindex(b.index))&(b.k==1)&(b.n>=2)]
        tags=ids|set(b.index)
        count=d.ids.map(lambda x:len(tags.intersection(x.split())))
        print(threshold,'positions',len(g),'distinct bodies',g.label.nunique(),'links with a match',int((count>0).sum()),'of',len(d),
              'counts',count.value_counts().to_dict())
        if threshold==1.5:
            print('remaining',d[count==0][['tile','row','ids']].head(5).to_string(index=False))
            print('station',g.code.value_counts().to_dict())
    return a
def replay(full=False):
    d,c,ids=sample()
    a=pd.read_csv(packet/'positions.csv',dtype={'id':str,'label':str,'code':str})
    tbl=pd.read_csv(packet/'elements.csv',dtype={'label':str})
    assert a.id.is_unique and tbl.label.is_unique
    assert set(a.label)==set(tbl.label)
    for code,src in [('I41',c.drop_duplicates('candid').set_index('candid')),('Q55',pd.read_csv(edge/'seeds.csv.gz').set_index('id'))]:
        z=a[a.code==code]
        np.testing.assert_allclose(src.loc[z.id,['ra','dec','mjd']],z[['ra','dec','mjd']],rtol=0,atol=2.e-8)
    with tempfile.TemporaryDirectory() as t:
        p=Path(t)
        fn=compile_code(p)
        y=scan(fn,p,list(prepare(a,tbl.epoch.iat[0],1.2)),tbl,window=6.,angular=.08)
        q=y[y.object.to_numpy()==a.label.to_numpy()[y.idx]].sort_values('idx').reset_index(drop=True)
        np.testing.assert_array_equal(q.idx,np.arange(len(a)))
        np.testing.assert_allclose(q.arcsec,a.arcsec,atol=.002)
        a['gap']=q.arcsec.to_numpy()
    print('small-step integrations')
    evaluate(a,c,d)
    if full:
        h=pd.DataFrame({'idx':np.arange(len(a)),'object':a.label,'arcsec':a.arcsec})
        b=check(a,tbl,h)
        print('independent adaptive integrations',len(b),'max difference',max(abs(b.gap-b.fast)),flush=True)
        evaluate(b,c,d)
    five()
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--full',action='store_true')
    opt=p.parse_args()
    if opt.freeze:export()
    replay(opt.full)
