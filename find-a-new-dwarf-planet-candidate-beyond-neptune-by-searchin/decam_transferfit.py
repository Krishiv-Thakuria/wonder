"""Check cross-field nominations with exposure-level gravitating solutions."""
from decam_transfer import *
from decam_colorcheck import screen as known
from decam_colorid import measure
from south_twofit import solve,Gravity
def nominations():
    a=arcs()
    stats=[json.loads(f.read_text()) for f in out.glob('*/stats.json')]
    q=pd.concat([pd.read_csv(f).assign(idx=int(f.parent.name)) for f in sorted(out.glob('*/other.csv'))],ignore_index=True)
    u=a.loc[q.idx].reset_index(drop=True)
    q['ids']=u.ids+' '+q.id
    q['key']=q.ids.map(lambda s:' '.join(sorted(s.split())))
    q['n']=u.n+q.ndet
    q=q.sort_values('mismatch').drop_duplicates('key')
    print('arcs',len(stats),'near',sum(x['near'] for x in stats),'admitted',sum(x['keep'] for x in stats),'unique',len(q),flush=True)
    return q
def raw(names):
    frames=[]
    files=sorted(work.glob('1???/measure.csv.gz'))+sorted(work.glob('1???/pairs/measure.csv.gz'))+sorted(stares.glob('*/measure.csv.gz'))+sorted(out.glob('batch-*/measure.csv.gz'))
    for f in files:
        a=pd.read_csv(f)
        b=a[a.objectid.isin(names)]
        if len(b):frames.append(b)
    return pd.concat(frames,ignore_index=True).drop_duplicates('measid')
def prepare(live=False):
    q=nominations()
    ids=set(' '.join(q.ids).split())
    m=raw(ids)
    missing=ids-set(m.objectid)
    ex=all_visits()
    u=timed(m[m.exposure.isin(ex.exposure)],ex)
    tab=known(u,set(u.objectid),Catalog())
    k=tab[tab.worst<1.5].set_index('id')
    q['tags']=q.ids.map(lambda s:'|'.join(sorted(set(k.name[i] for i in s.split() if i in k.index))))
    tab.to_csv(out/'known.csv',index=False)
    q.to_csv(out/'trials.csv.gz',index=False)
    print('masters',len(ids),'measured',len(ids)-len(missing),'open',len(missing),'tagged',len(k),'untagged trials',sum(q.tags==''),flush=True)
    a=q[(q.tags=='')&q.id.isin(missing)].sort_values(['H','dv'])
    print('open untagged',a.id.nunique(),'H below 6',a[a.H<6].id.nunique(),flush=True)
    if live and len(a):
        t=a.drop_duplicates('id')
        for j in range(0,len(t),83):
            import hashlib
            block=t.iloc[j:j+83]
            h=hashlib.sha256(' '.join(block.id).encode()).hexdigest()[:12]
            b=out/('batch-'+h)
            b.mkdir(exist_ok=True)
            if stop():return
            z=measure(block,b)
            if z is None:return
            time.sleep(92)
    return q,u,ex
def fit():
    q,u,ex=prepare()
    u=u.assign(sigma=u.sig,ratio=u.fwhm/ex.set_index('expnum').fwhm.loc[u.expnum].to_numpy(),code='W84')
    g=Gravity(55000.,62000.)
    groups={key:b for key,b in u.groupby('objectid')}
    results=[]
    for i,r in q[q.tags==''].iterrows():
        if stop():return
        ids=r.ids.split()
        if not all(k in groups for k in ids):continue
        b=pd.concat([groups[k] for k in ids],ignore_index=True).sort_values('mjd')
        if len(b)!=r.n or not b.expnum.is_unique:continue
        try:f,c=solve(b,r,g)
        except (ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError):continue
        n=(b.mjd-.6).astype(int).nunique()
        results.append(dict(idx=r.idx,ids=r.ids,nights=n,offset=r.mismatch,dv=r.dv,**c))
        if len(results)%70==0:print('fit',len(results),flush=True)
    if not results:return
    d=pd.DataFrame(results)
    d.to_csv(out/'fits.csv',index=False)
    b=d[(d.q>15)&(d.e<1)&(d.p>.005)]
    print('available',len(d),'credible dynamics',len(b),'H<6.2',sum(b.H<6.2),flush=True)
    print(b.nsmallest(12,'H')[['idx','ids','nights','n','H','r','q','inc','p','shape','spread']].round(3).to_string(index=False))
if __name__=='__main__':fit()
