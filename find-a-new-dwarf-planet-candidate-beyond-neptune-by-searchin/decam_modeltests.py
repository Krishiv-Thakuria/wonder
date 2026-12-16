"""Check the three triples with no close high-significance DR10 counterpart."""
from decam_angularmodels import *
from decam_colorextra import query,check
from decam_angulargraph import points,all_visits
from decam_colorid import measure
from decam_colorblind import retrieve
from survey_api import nsc,write
fields={1011:[42,81],1040:[3]}
def tests():
    for i,js in fields.items():
        p=work/str(i)
        q=p/'model-tests'
        q.mkdir(exist_ok=True)
        for j in js:
            d=pd.read_csv(p/'best'/f'plan-{j}.csv')
            f=q/f'extra-{j}.csv.gz'
            live=not f.exists()
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            if live:
                parts=[]
                for left in range(0,len(d),6):
                    if (ROOT/'halt').exists() or (work/'stop').exists():return
                    part=q/f'part-{j}-{left}.csv.gz'
                    if not part.exists():
                        b=nsc(query(d.iloc[left:left+6]),timeout=195)
                        if not b.startswith(b'mjd,ra,dec') or b.count(b'\n')>=3000:raise ValueError(b[:70])
                        write(part,b)
                        print(i,j,left,b.count(b'\n')-1,'rows',flush=True)
                        if left+6<len(d):time.sleep(83)
                    parts.append(pd.read_csv(part))
                pd.concat(parts,ignore_index=True).drop_duplicates('measid').to_csv(f,index=False)
            z=check(pd.read_csv(f),d)
            print(i,j,'epochs',len(d),'measurements',len(z),'near',sum(z.scaled<4.),flush=True)
            print(z[['expnum','mjd','V','miss','sig','scaled','objectid','flags']].head(6).round(4).to_string(index=False),flush=True)
            if live:time.sleep(112)
def neighbors(i,ex):
    p=work/str(i)
    q=p/'model-check'
    q.mkdir(exist_ok=True)
    m=points(p,ex)
    d=pd.read_csv(p/'best'/'four.csv')
    ids=' '.join(d[d.trial.isin(fields[i])].ids).split()
    x=m[m.objectid.isin(ids)].groupby('objectid')[['ra','dec','mjd']].mean().reset_index()
    f=q/'near.csv.gz'
    if i==1040 and list((p/'anchors').glob('near-*.csv.gz')):
        a=pd.concat([pd.read_csv(t) for t in (p/'anchors').glob('near-*.csv.gz')]).drop_duplicates('id')
    else:
        live=not f.exists()
        a=retrieve(x,f,.0037)
        if live:time.sleep(98)
    gap=AS*norm(vec(a.ra,a.dec)[:,None]-vec(x.ra,x.dec))
    dt=abs(a.mjd.to_numpy()[:,None]-x.mjd.to_numpy())
    z=a.assign(dist=gap.min(axis=1),dt=dt.min(axis=1),target=x.objectid.to_numpy()[gap.argmin(axis=1)])
    b=z[((z.dist<9)&(z.dt<.37))|((z.dist<1.6)&(z.ndet<450))].sort_values('dist')
    b.to_csv(q/'targets.csv',index=False)
    if len(b)<175 and b.ndet.sum()<2500 and not (ROOT/'halt').exists():return measure(b,q)
if __name__=='__main__':tests()
