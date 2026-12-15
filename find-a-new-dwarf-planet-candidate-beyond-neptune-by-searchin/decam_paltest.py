"""Refit all unshifted Palomar matches with individual alert positions."""
from decam_gravity import *
from pathlib import Path
folder=out/'pal'
archive=Path('measurements')/'palomar-mixed'
def freeze():
    archive.mkdir(exist_ok=True,parents=True)
    counts=[]
    for p in sorted(folder.glob('???.json')):
        a=json.loads(p.read_text())
        for name in ['hits','counts']:
            for j,n in enumerate(a.pop(name)):a[name+str(j)]=n
        counts.append(a)
    pd.DataFrame(counts).to_csv(archive/'fields.csv',index=False)
    h=pd.concat([pd.read_csv(f).assign(tile=int(f.stem)) for f in sorted(folder.glob('???.csv'))],ignore_index=True)
    h.to_csv(archive/'hits.csv',index=False)
    x=h[h.control==0]
    s=pd.read_csv(out/'seeds.csv.gz').loc[x.trial.unique()].copy()
    s.to_csv(archive/'seeds.csv',index_label='trial')
    b=pd.read_csv(out/'measurements.csv',dtype={'code':str,'source':str})
    b=b[b.uid.isin(set(map(int,' '.join(s.ids).split())))]
    b.to_csv(archive/'original.csv',index=False)
    new=[]
    for i,r in x.groupby('tile'):
        a=zm.measure(i)[1]
        a=a[a.oid.isin(r.id)].copy()
        new.append(a)
    y=pd.concat(new,ignore_index=True).drop_duplicates(['oid','candid'])
    y.to_csv(archive/'new.csv',index=False)
def evaluate():
    b=pd.read_csv(archive/'original.csv',dtype={'code':str,'source':str})
    s=pd.read_csv(archive/'seeds.csv').set_index('trial')
    h=pd.read_csv(archive/'hits.csv')
    z=pd.read_csv(archive/'new.csv',dtype={'candid':str})
    c=pd.read_csv(archive/'fields.csv')
    print('fields',len(c),'counts',c.sum().to_dict())
    print('trials',len(s),'observations',len(b),len(z),'sources',z.oid.nunique(),flush=True)
    g=Gravity(49000.,61800.)
    rows=[]
    for r in h[h.control==0].itertuples():
        p=s.loc[r.trial]
        a=b[b.uid.isin(list(map(int,p.ids.split())))].drop_duplicates(['code','source']).sort_values('mjd')
        w=z[z.oid==r.id]
        extra=w[~w.candid.isin(a.source)].copy()
        if not len(extra):
            print('no new point',r.trial,r.id,flush=True)
            continue
        extra=extra.assign(code='I41',source=extra.candid,origin='ZTF',uid=-1,name=extra.oid)
        both=pd.concat([a,extra[a.columns]],ignore_index=True).sort_values('mjd')
        f=solve(a,p,g)
        miss,sig=hold(f,extra)
        q=p.copy()
        q[cols]=f.state
        m=solve(both,q,g)
        e=elements(m.state)
        prob=chi2.sf(m.chi2,2*len(both)-6)
        row=dict(trial=r.trial,id=r.id,n=len(both),added=len(extra),duplicated=len(w)-len(extra),miss=miss,sig=sig,
            nights=both.mjd.astype(int).nunique(),first=f.rms,rms=m.rms,p=prob,worst=max(norm(m.res)),dV=np.ptp(both.V),**e)
        rows.append(row)
        if e['e']<1 and m.rms<.6:
            q[cols]=m.state
            hidden=[]
            for k,t in both.groupby(both.mjd.astype(int)):
                model=solve(both.drop(t.index),q,g)
                hidden.append(hold(model,t)[0])
            row['maxhold']=max(hidden)
    u=pd.DataFrame(rows)
    print('trials',len(u),'duplicated',sum(u['duplicated']),'four nights',sum(u.nights>=4),'elliptic',sum(u.e<1),'p>.01',sum(u.p>.01))
    print(u.nsmallest(9,'rms')[['trial','id','added','nights','miss','sig','rms','r','q','dV','p']].round(4).to_string(index=False))
    return u
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    q=evaluate()
    if a.freeze:q.to_csv(archive/'gravity.csv',index=False)
    else:
        z=pd.read_csv(archive/'gravity.csv')
        np.testing.assert_allclose(q[['rms','miss']],z[['rms','miss']],atol=.003,rtol=.0001)
