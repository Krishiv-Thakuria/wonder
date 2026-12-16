"""Obtain every available positive or negative detection for incomplete alert groups."""
from sky_jointedges import *
from ztf_catalog import fetch,cols
from sky_drift import sql
from sky_driftfit import measure

rows=[3780,5111,5115]
def extra(master=folder):
    z=pd.read_csv(master/'associations.csv.gz')
    d=pd.concat([pd.read_csv(f) for f in sorted(master.glob('*/seeds.csv.gz'))]).drop_duplicates('id')
    t=d[d.code=='I41']
    counts=z.groupby('oid').candid.nunique()
    names=sorted(t.loc[t.id.map(counts).fillna(0)<2,'id'])
    print('incomplete',len(names),flush=True)
    if not names or stop():return z
    assert all(v.startswith('ZTF') and v.isalnum() for v in names)
    for i in range(0,len(names),72):
        if i:time.sleep(75)
        if stop():return
        group=names[i:i+72]
        s=','.join("'"+v+"'" for v in group)
        a=fetch(f'SELECT {cols} FROM ztf.detection AS d WHERE d.oid IN ({s})')
        assert set(a.oid)<=set(group)
        z=pd.concat([z,a],ignore_index=True).drop_duplicates(['candid','oid'])
        print('requery',len(group),len(a),a.oid.nunique(),flush=True)
    z.to_csv(master/'supplemented.csv.gz',index=False)
    print('total',len(z),'still incomplete',sum(t.id.map(z.groupby('oid').candid.nunique()).fillna(0)<2))
    return z

def six():
    q=folder/'50'
    d=pd.read_csv(q/'gravity.csv').set_index('row')
    h=pd.read_csv(q/'hits.csv')
    ids=set(' '.join(d.loc[rows].ids).split())|set(h[h.row.isin(rows)&(h.control==0)].id)
    b=pd.DataFrame({'object_id':sorted([int(j[2:]) for j in ids if j.startswith('SM')])})
    if stop():return
    z=get(sql(b),500)
    z.to_csv(q/'six.csv',index=False)
    a=measure(z)
    a.to_csv(q/'points.csv',index=False)
    return a
if __name__=='__main__':
    extra()
    six()
