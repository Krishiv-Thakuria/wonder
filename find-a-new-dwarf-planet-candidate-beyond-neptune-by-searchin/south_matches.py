"""Re-evaluate possible foreground coincidences at a finer integration step."""
from south_priorbatch import *

def refine(p,name,step=1.2):
    d=pd.read_csv(p/'targets.csv.gz',dtype={'id':str,'code':str})
    src=sorted((p/name).glob('[0-9]*.csv'))
    v=pd.concat([pd.read_csv(f,dtype={'object':str}) for f in src if f.stat().st_size>50],ignore_index=True)
    a=read(name)
    epoch=a.epoch.mode().iat[0]
    table=a[(a.epoch==epoch)&(a.a*(1.-a.e)>1.53)&(a.a<15.)]
    assert len(src)==(len(table)+25999)//26000
    b=table[table.label.isin(v.object)].copy()
    ix=d.index[d.index.isin(v.idx)]
    t=d.loc[ix].reset_index(drop=True)
    print(name,'initial',len(v),'distinct objects',len(b),'positions',len(t),flush=True)
    work=p/('fine-'+name)
    fn=compile_code(work)
    h=scan(fn,work,list(prepare(t,epoch,step)),b,window=6.,angular=.08)
    if not len(h):return
    h['idx']=ix[h.idx]
    x=h.merge(v[['idx','object','arcsec']].rename(columns={'arcsec':'coarse'}),on=['idx','object'],how='left')
    x=x.merge(b[['label','a','e','i']],left_on='object',right_on='label',how='left')
    x=x.join(d,on='idx')
    x['ref']=name
    print('within 6',len(x),'within 1.5',sum(x.arcsec<1.5),'median',x.arcsec.median())
    x.to_csv(p/f'fine-{name}.csv',index=False)
    return x

def report(p=base):
    z=pd.concat([pd.read_csv(f,dtype={'id':str,'label':str,'code':str}) for f in p.glob('fine-*.csv')],ignore_index=True)
    d=pd.read_csv(p/'targets.csv.gz',dtype={'id':str,'code':str})
    z=z.sort_values('arcsec').drop_duplicates('idx')
    a=z[z.arcsec<1.5]
    print('measured',len(d),'under 1.5',len(a),a.groupby('code').size().to_dict(),'unique',a.label.nunique(),flush=True)
    ids=set(a.id)
    w=Path('measurements/three-season-mixed')
    v=pd.read_csv(w/'verified.csv.gz')
    v=v[(v.q>10)&(v.e<1)&(v.rms<.34)&(v.maxerr<.73)].copy()
    b=pd.read_csv(w/'associations.csv.gz',dtype={'candid':str})
    b['known']=b.candid.isin(ids)
    oid=b.groupby('oid').known.all()
    allnames=ids|set(oid[oid].index)
    v['removed']=v.ids.map(lambda s:len(set(s.split())&allnames))
    print('mixed',len(v),'counts per fitted link',v.removed.value_counts().to_dict())
    print(v[v.removed==0][['tile','row','n','H','ids']].head(6).to_string(index=False))
    print('strongest IDs for 16')
    print(z[z.id.isin(['110621_16248','111133_17025','111645_14301','SM2174414412','111134_13493'])][['id','label','a','H','V','arcsec','coarse']].round(5).to_string(index=False))
    v.to_csv(p/'mixed-checks.csv',index=False)
    return a

if __name__=='__main__':
    for name in ['NUMBR','UNNUM']:
        if not (base/f'fine-{name}.csv').exists() and not stop():refine(base,name)
    report()
