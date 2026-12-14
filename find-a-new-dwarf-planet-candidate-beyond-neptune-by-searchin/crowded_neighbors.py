"""Test for persistent sources near the six-position fits and the known control."""
from pathlib import Path
import argparse,hashlib,time
import pandas as pd,numpy as np
from survey_api import nsc,write
from crowded_confirmation import out
from sky import vec,AS,norm,basis,unit

sample=Path('measurements')
saved=sample/'crowded-neighbors.csv'
offsets=np.array([[0.,0.]]+[[x,y] for x in [-10.,0.,10.] for y in [-10.,0.,10.] if x or y])


def members():
    records=[]
    for name in ['gri','z','TV158']:
        if name=='TV158':
            q=pd.read_csv(sample/'tv158-all.csv')
        else:
            a=pd.read_csv(sample/(name+'-refit.csv'))
            ids=set(' '.join(a[a.hold<1].ids).split())
            q=pd.read_csv(sample/(name+'-six.csv'))
            q=q[q.id.isin(ids)]
            assert len(q)==len(ids)
        for r in q.itertuples():
            records.append(dict(band=name,anchor=r.id,ra0=r.ra,dec0=r.dec,flag=r.flags))
    return pd.DataFrame(records).sort_values(['band','anchor']).reset_index(drop=True)


def fetch(d):
    out.mkdir(exist_ok=True,parents=True)
    rows=[]
    for j in range(0,len(d),15):
        b=d.iloc[j:j+15]
        expr=' or '.join(f'q3c_radial_query(ra,dec,{r.ra0:.9f},{r.dec0:.9f},0.005)' for r in b.itertuples())
        query='select id,ra,dec,ndet,deltamjd,pmra,pmdec,gmag,rmag,imag,zmag from nsc_dr2.object where ndet>=3 and deltamjd>365 and ('+expr+')'
        p=out/('stars-'+hashlib.sha256(query.encode()).hexdigest()[:15]+'.csv.gz')
        if not p.exists():
            a=nsc(query,timeout=95)
            if not a.startswith(b'id,ra,dec,ndet,') or not a.endswith(b'\n'):raise ValueError('invalid table')
            write(p,a)
            time.sleep(4)
        data=pd.read_csv(p)
        print('batch',j,len(b),'sources',len(data),flush=True)
        rows.append(data)
    q=pd.concat(rows,ignore_index=True).drop_duplicates('id')
    q.to_csv(out/saved.name,index=False)
    return q


def report(d,q):
    xyz=vec(q.ra,q.dec)
    assert q.id.is_unique and (q.ndet>=3).all() and (q.deltamjd>365).all()
    rows=[]
    for r in d.itertuples():
        p=vec(r.ra0,r.dec0)
        u=unit(p+offsets@basis(p)[:2]/AS)
        delta=AS*norm(xyz[None,:,:]-u[:,None,:])
        j=delta.argmin(axis=1)
        for k,i in enumerate(j):
            rows.append(dict(band=r.band,anchor=r.anchor,flag=r.flag,control=k,sep=delta[k,i],
                             star=q.id.iloc[i],ndet=q.ndet.iloc[i],days=q.deltamjd.iloc[i]))
    a=pd.DataFrame(rows)
    print('anchors',len(d),'unique neighbors',len(q))
    for tag,b in a.groupby('band'):
        print(tag,'positions',len(b)//9)
        for radius in [0.5,1.,2.]:
            n=b[b.sep<radius].groupby('control').size().reindex(range(9),fill_value=0)
            print('within',radius,'center',n.iloc[0],'offsets',n.iloc[1:].tolist(),'mean',n.iloc[1:].mean())
    w=a[(a.control==0)&(a.sep<1.5)].sort_values('sep')
    print(w.round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fetch',action='store_true')
    d=members()
    q=fetch(d) if p.parse_args().fetch else pd.read_csv(saved)
    report(d,q)
