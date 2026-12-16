"""Reproduce three-season accounting, a false fifth visit and satellite control."""
from sky_jointedges import *
from sky_jointtest import vectors,predict
from sky_jointverify import test
from ztf_extra import offsets
import argparse

saved=Path('measurements/three-season-mixed')
def export(dest=saved,source=folder):
    dest.mkdir(parents=True,exist_ok=True)
    def merge(name):
        return pd.concat([pd.read_csv(f) for f in sorted(source.glob('*/'+name))],ignore_index=True)
    a=merge('gravity.csv')
    a.to_csv(dest/'fits.csv.gz',index=False)
    h=merge('hits.csv')
    h.to_csv(dest/'hits.csv.gz',index=False)
    v=merge('seeds.csv.gz').drop_duplicates('id')
    v.to_csv(dest/'seeds.csv.gz',index=False)
    z=pd.read_csv(source/'associations.csv.gz')
    z.to_csv(dest/'associations.csv.gz',index=False)
    stats=pd.DataFrame([dict(tile=int(f.parent.name),**json.loads(f.read_text())) for f in sorted(source.glob('*/stats.json'))])
    stats.to_csv(dest/'search.csv',index=False)
    for name in ['consistent','verified']:
        if (source/(name+'.csv')).exists():
            q=pd.read_csv(source/(name+'.csv'))
            q.to_csv(dest/(name+'.csv.gz'),index=False)
    if source==folder:
        m=pd.read_csv(folder/'42'/'moon.csv')
        m.to_csv(dest/'nereid.csv',index=False)
        c=pd.read_csv(folder/'cybele.csv')
        c.to_csv(dest/'cybele.csv',index=False)
        q=pd.read_csv(folder/'50'/'points.csv')
        q.to_csv(dest/'points.csv',index=False)
        cards=[]
        for f in sorted((folder/'jpl').glob('ZTF*.csv')):
            data=pd.read_csv(f)
            if set(data.candid)==set(z[z.oid==f.stem].candid):
                cards.append(data)
        if cards:pd.concat(cards,ignore_index=True).to_csv(dest/'known.csv',index=False)

def recover(r,seeds,h):
    d=seeds.loc[r['ids'].split()].reset_index()
    t,b,u=vectors(h)
    f=Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,np.where(d.code==site,.23,.26),epoch=r.epoch,
          limits=(t.min()-12,t.max()+2)).solve(r[statecols].to_numpy(float))
    p=predict(f,t,b)
    xy=AS*np.einsum('nij,nj->ni',basis(p)[:,:2],u-p)
    sep=norm(xy-offsets[h.control])
    print('refit',r.tile,r.row,'RMS',round(f.rms,5),'forecasts',len(h),'max numerical change',round(max(abs(sep-h.sep)),6))
    assert abs(f.rms-r.rms)<1.e-4 and max(abs(sep-h.sep))<.02
    return sep

def check(dest=saved,full=False):
    stats=pd.read_csv(dest/'search.csv')
    a=pd.read_csv(dest/'fits.csv.gz')
    h=pd.read_csv(dest/'hits.csv.gz')
    s=pd.read_csv(dest/'seeds.csv.gz').set_index('id')
    z=pd.read_csv(dest/'associations.csv.gz')
    print('regions',len(stats),'memberships',stats.n.sum(),'refined',stats.refine.sum(),'gravity',len(a),'bound',(a.e<1).sum())
    print('counts',np.sum([json.loads(v) for v in stats.counts],axis=0))
    print('seeds',s.code.value_counts().to_dict(),'alert groups',z.oid.nunique(),'measurements',len(z))
    print('trials',int(a.trials.sum()),'nearest <2.5',int(sum(a.nearest<2.5)))
    print('hits',h.groupby('control').size().reindex(range(9),fill_value=0).tolist())
    print('by area',h[h.control==0].groupby('tile').size().to_dict())
    assert not a.duplicated(['tile','row']).any() and len(s)==s.index.nunique()
    for tile,g in h.groupby('tile'):
        row=g[g.control==0].nsmallest(1,'sep')
        if len(row):
            r=a[(a.tile==tile)&(a.row==row.row.iloc[0])].iloc[0]
            recover(r,s,g[g.row==r.row])
    if (dest/'nereid.csv').exists():
        for label in ['nereid','cybele','known']:
            if not (dest/(label+'.csv')).exists():continue
            d=pd.read_csv(dest/(label+'.csv'))
            gaps=AS*norm(vec(d.ra,d.dec)-vec(d.jplra,d.jpldec))
            print(label,len(d),d.oid.nunique(),np.round([d.mjd.min(),d.mjd.max()],5),'miss',np.round(np.quantile(gaps,[0,.5,1]),4))
            if label=='nereid':
                b=h[(h.control==0)&(h.tile==42)&(h.code=='I41')]
                assert set(b.id)==set(d.oid) and max(gaps)<.6
                print('Nereid forecasts',len(b),'links',b.row.nunique())
            if label=='cybele':assert max(gaps)<.24
    if (dest/'points.csv').exists():
        from sky_edgefive import join,run
        run(join(dest,z),a[a.tile==50],h[h.tile==50])
    f=dest/'verified.csv.gz'
    if not f.exists():return
    v=pd.read_csv(f)
    clean=v[(v.q>10)&(v.e<1)&(v.rms<.34)&(v.maxerr<.73)]
    print('verified',len(v),'selected',len(clean),'tiles',clean.tile.value_counts().to_dict())
    print('unshifted hits on selected',len(clean.merge(h[h.control==0],on=['tile','row'])))
    for label in ['known','cybele','nereid']:
        p=dest/(label+'.csv')
        if not p.exists():continue
        d=pd.read_csv(p)
        gaps=AS*norm(vec(d.ra,d.dec)-vec(d.jplra,d.jpldec))
        worst=pd.Series(gaps).groupby(d.oid).max()
        ids=set(worst[worst<1.].index)
        good=clean.ids.map(lambda x:bool(ids.intersection(x.split())))
        print('explained',label,int(good.sum()))
        clean=clean[~good]
    print('remaining',len(clean))
    if full:
        a=a.set_index(['tile','row'])
        for _,r in v.iterrows():
            q=test(a.loc[(r.tile,r.row)],s,z)
            assert abs(q['rms']-r.rms)<1.e-4 and abs(q['maxerr']-r.maxerr)<1.e-3
        print('individual checks repeated',len(v))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    if args.freeze:export()
    check(full=args.full)
