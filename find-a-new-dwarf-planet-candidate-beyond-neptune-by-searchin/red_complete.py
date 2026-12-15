"""Reconcile the completed field with the two earlier z-band snapshots."""
from red_extension import out,cols,holdout,saved,folder,json,pd,np,argparse
from crowded_report import ident

prefix='z-last-'
names=dict(audit='crowded-z',refit='z-refit',blocks='z-blocks',positions='z-six')


def early(tag):
    return pd.concat([pd.read_csv(saved/(key+'.csv')) for key in [names[tag],'z-next-'+tag]],ignore_index=True)


def build():
    for tag,key in [('blocks','block'),('audit','path'),('refit','path')]:
        a=pd.read_csv(out/('z-'+tag+'.csv'))
        b=early(tag)
        assert set(b[key])<=set(a[key])
        c=a[~a[key].isin(b[key])]
        assert len(b)+len(c)==len(a)
        c.to_csv(out/(prefix+tag+'.csv'),index=False)
    ids=set(' '.join(c.ids).split())
    x=pd.read_csv(out/'z-six.csv')
    x=x[x.id.isin(ids)]
    assert len(x)==len(ids)
    x.to_csv(out/(prefix+'positions.csv'),index=False)
    history=[]
    for r in c[c.hold<1].itertuples():
        k='dense28-'+r.path+'-'+'-'.join(r.added.split())
        result=json.loads((folder/(k+'.json')).read_text())
        result['nominal']=len(pd.read_csv(folder/(k+'-near.csv')))
        history.append(result)
    (out/(prefix+'history.json')).write_text(json.dumps(history,indent=2)+'\n')


def report(w):
    def read(tag):return pd.read_csv(w/(prefix+tag+'.csv'))
    def allrows(tag):return pd.concat([early(tag),read(tag)],ignore_index=True)
    a=allrows('audit')
    b=allrows('blocks')
    z=allrows('refit')
    x=allrows('positions').drop_duplicates('id').set_index('id')
    v=pd.read_csv(saved/'z-visits.csv')
    assert b.block.is_unique and {int(t[6:]) for t in b.block}==set(v.block)
    assert a.key.is_unique and all(r.path==ident(r) for r in a.itertuples())
    print('total',len(b),'visits',len(v),'rows',v.rows.sum(),'new blocks',len(read('blocks')))
    print('counts',b.sum(numeric_only=True).to_dict())
    for tag,t in [('additional',read('audit')),('combined',a)]:
        print(tag,'distinct',len(t),'fast',sum(t.fast>0),'predictions',int(t.tests.sum()),
              'matches',[int(t['count'+str(i)].sum()) for i in range(9)])
    assert set(a[a.count0>0].path)==set(z.path)
    print('refits',len(z),'distinct paths',z.path.nunique())
    paths=a.set_index('path')
    passed=[]
    for r in z.itertuples():
        sel=paths.loc[r.path]
        d=x.loc[r.ids.split()].sort_values('mjd')
        assert set(r.ids.split())==set(sel.ids.split()+r.added.split())
        v=holdout(d,sel.epoch,sel[cols].values.astype(float))
        assert abs(v['rms']-r.rms)<1.e-5,(r.path,v['rms'],r.rms)
        assert (v.get('hold',np.inf)<1)==(r.hold<1)
        if r.hold<1:
            passed.append(dict(ids=' '.join(sorted(d.index)),path=r.path,span=np.ptp(d.mjd),
                               flags=sum(d['flags']!=0),spread=d.V.std(),r=v['r'],H=v['H'],hold=v['hold'],rms=v['rms']))
    q=pd.DataFrame(passed).drop_duplicates('ids')
    print('passed',len(passed),'unique',len(q),'new trials passed',sum(read('refit').hold<1))
    print(q.drop(columns=['ids']).sort_values('spread').round(4).to_string(index=False))
    history=json.loads((w/(prefix+'history.json')).read_text())
    h=read('refit')
    assert {tuple(sorted(row['ids'])) for row in history}=={tuple(sorted(s.split())) for s in h[h.hold<1].ids}
    print('archive search for additional cases',len(history),'nominal',sum(r['nominal'] for r in history),
          'solutions',sum(len(r['solutions']) for r in history))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    live=p.parse_args().live
    if live:build()
    report(out if live else saved)
