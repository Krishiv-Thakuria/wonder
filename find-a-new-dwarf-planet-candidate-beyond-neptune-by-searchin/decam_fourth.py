"""Check motion-based mixed-site hypotheses on independent NSC exposures."""
from decam_join import *
from ztf_extra import build,match
from season_fifth import negative
from sky import unit,lonlat
def inputs():
    p=pd.read_csv(out/'input.csv.gz',dtype={'name':str,'code':str})
    s=pd.read_csv(out/'seeds.csv.gz')
    ids=np.fromstring(' '.join(s.ids),sep=' ',dtype=int).reshape(-1,3)
    s[keys3]=pd.Index(p.uid).get_indexer(ids.ravel()).reshape(-1,3)
    assert min(s[keys3].min())>=0
    s['l']=s.k
    s['V']=np.median(p.V.to_numpy()[s[keys3].values],axis=1)
    s['minS']=p.S.to_numpy()[s[keys3].values].min(axis=1)
    s['trial']=s.index
    v=unit(s[cols[:3]].values)
    return p,s[negative(s[cols].values)].copy(),v
def predict_fields(last=14):
    p,s,v=inputs()
    print('bound',len(s),'all',len(v),'H<5.5',sum(s.H<5.5),flush=True)
    fn=build(out)
    ex=dm.all_visits()
    fields=list(dm.pointings())
    table,_=dm.tables()
    fields.extend((f'anu-{k:02d}',None,(table.ra[k],table.dec[k],1.2)) for k in range(last))
    for tag,path,r in fields:
        if (ROOT/'halt').exists() or (out/'halt').exists():break
        flag=out/(tag+'-four.json')
        if flag.exists():continue
        take=norm(v[s.index]-vec(*r[:2]))*AS<15*3600
        if not take.any():continue
        part=s[take].copy().reset_index(drop=True)
        d=dm.collect([(tag,path,r)],ex) if path else dm.frame(int(tag[-2:]),ex)
        d=d.dropna(subset=['V']).reset_index(drop=True)
        if not len(d):continue
        q,tot=match(fn,d,part,(*r[:2],r[2]+.025),out,window=6500.,station='W84',seeds=p)
        counts=[0]*9
        if len(q):
            q['dv']=abs(part.V.to_numpy()[q.trial]-d.V.to_numpy()[q.member])
            q['trial']=part.trial.to_numpy()[q.trial]
            q=q[(q.dv<1.25)&(q.sep<2.0)].copy()
            if len(q):
                counts=q.groupby('control').size().reindex(range(9),fill_value=0).to_list()
                for k in ['ra','dec','mjd','expnum','V','filter','ndet']:
                    q[k]=d[k].to_numpy()[q.member]
                q.to_csv(out/(tag+'-four.csv.gz'),index=False)
        print(tag,len(part),len(d),tot.tolist(),counts,flush=True)
        flag.write_text(json.dumps(dict(field=tag,n=len(d),trials=len(part),counts=tot.tolist(),hits=counts)))
if __name__=='__main__':predict_fields()
