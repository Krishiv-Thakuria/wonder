"""Repeat the two-motion exposures, extra-night tests and foreground audit."""
from south_twoother import *
from south_twoprior import where
from decam_colorcheck import screen,Catalog
from sky import DATA
import south_replay as old
import sys,shutil,tempfile
packet=Path('measurements/two-motions')

def freeze():
    packet.mkdir(exist_ok=True)
    a,q=gather()
    a.to_csv(packet/'trials.csv.gz',index=False)
    q[cols].to_csv(packet/'groups.csv.gz',index=False)
    for name in ['sky.csv','hits.csv','survey.csv','refit.csv.gz','layout.csv']:
        shutil.copyfile(base/name,packet/name)
    stats=[json.loads(f.read_text()) for f in sorted(base.glob('*/stats.json'))]
    (packet/'search.json').write_text(json.dumps(stats)+'\n')
    pieces=[]
    for p in sorted(base.glob('camera-*/measure.csv.gz')):pieces.append(pd.read_csv(p))
    d=pd.concat(pieces,ignore_index=True)
    v=packet/'camera-all'
    v.mkdir(exist_ok=True)
    d.to_csv(v/'measure.csv.gz',index=False)
    z,h=hit_data()
    (packet/'held').mkdir(exist_ok=True)
    z.to_csv(packet/'held'/'measure.csv.gz',index=False)
    ex=all_visits()
    ex[ex.exposure.isin(set(d.exposure)|set(z.exposure))].to_csv(packet/'camera.csv',index=False)
    a=pd.read_csv(base/'refit.csv.gz')
    a=a[(a.p>.01)&(a.q>15)&(a.e<1)&(a.H<6.2)]
    ids=set(' '.join(a.ids).replace('+',' ').split())
    k=tags(where).reset_index()
    m=k[k.id.isin(ids)].sort_values('id')
    m[['id','code','mjd','ra','dec','V','label','arcsec']].to_csv(packet/'foreground.csv',index=False)
    chunks=[]
    for name,x in m.groupby('ref'):
        table=old.read(name)
        chunks.append(table[table.label.isin(x.label)][old.fields])
    pd.concat(chunks,ignore_index=True).to_csv(packet/'elements.csv',index=False)
    if not (base/'distant.csv').exists():
        m=pd.read_csv(base/'points.csv.gz')
        b=m[m.code=='W84'].rename(columns={'id':'objectid'})
        screen(b,set(b.objectid),Catalog()).to_csv(base/'distant.csv',index=False)
    match=pd.read_csv(base/'distant.csv')
    orbit=set(match[match.worst<1.5].name)
    lines=[s for s in (DATA/'Distant.txt').read_text().splitlines() if s[166:194].strip() in orbit]
    assert len(lines)==len(orbit)
    (packet/'Distant.txt').write_text('\n'.join(s.rstrip() for s in lines)+'\n')
    for n in [437260,437269]:
        body=(base/'outside'/'case'/f'cone-{n}.txt').read_text()
        lines=[line.rstrip() for line in body.splitlines() if not line.startswith('# Ticket')]
        (packet/f'cone-{n}.txt').write_text('\n'.join(lines).rstrip()+'\n')

def small_bodies():
    a=pd.read_csv(packet/'foreground.csv',dtype={'label':str})
    t=pd.read_csv(packet/'elements.csv',dtype={'label':str})
    assert t.label.is_unique and set(t.label)==set(a.label)
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp)
        fn=old.compile_code(p)
        h=old.scan(fn,p,list(old.prepare(a,t.epoch.iat[0],1.2)),t,window=6.,angular=.08)
        z=h[h.object.to_numpy()==a.label.to_numpy()[h.idx]].sort_values('idx')
        np.testing.assert_array_equal(z.idx,np.arange(len(a)))
        np.testing.assert_allclose(z.arcsec,a.arcsec,atol=.002)
    return a.set_index('id')

def verify(full=False):
    import south_twodata as obs
    stats=json.loads((packet/'search.json').read_text())
    a=pd.read_csv(packet/'trials.csv.gz')
    assert len(stats)==80 and len(a)==sum(x['fits'] for x in stats)==a.ids.nunique()==1927
    print('counts',np.sum([v['counts'] for v in stats],axis=0))
    q=pd.read_csv(packet/'groups.csv.gz')
    ex=pd.read_csv(packet/'camera.csv')
    oldbase=obs.base
    try:
        obs.base=packet
        d=obs.points(q,ex)
    finally:obs.base=oldbase
    z,h=hit_data(packet,False)
    t=other(z,ex)
    hits=pd.read_csv(packet/'hits.csv')
    print('within 3.6',hits.groupby('control').size().to_dict())
    assert len(h)==37 and len(hits)==379
    r,u,n=check(a,d,h,t,limit=not full)
    report(r,u,n)
    assert len(u)==36 and u.p.max()<3.e-9
    v=rescue(a,d,h,t,pd.read_csv(packet/'sky.csv'))
    assert v.p.item()<1.e-110
    if not full:r=pd.read_csv(packet/'refit.csv.gz')
    assert len(r)==1784
    k=small_bodies()
    b=shortlist(r,k)
    assert len(b)==8
    final=b[(b['shape']>.75)&(b.spread<1.4)]
    assert len(final)==1 and final.tile.item()==12 and final.trial.item()==20
    ids=final.ids.item().split()
    y=d[(d.code=='W84')&d.id.isin(ids)].rename(columns={'id':'objectid'})
    tag=screen(y,set(y.objectid),Catalog(packet))
    known=tag[tag.worst<1.5].iloc[0]
    print(known.to_dict())
    assert known['name']=='(523705) 2014 HE200' and known.worst<.08
    for n in [437260,437269]:
        lines=(packet/f'cone-{n}.txt').read_text().splitlines()
        line=next(x for x in lines if '2014 HE200' in x)
        print('SkyBoT',n,line.split('|')[7].strip())

if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    verify('--full' in sys.argv)
