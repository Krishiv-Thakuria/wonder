"""Offline recovery of a known moon and five slowly moving main-belt bodies."""
from sky_driftfit import *
from sky_drifthorizons import one
packet=Path('measurements/sky-drift')
def export():
    packet.mkdir(exist_ok=True)
    a=pd.read_csv(drift/'selection.csv.gz').iloc[:224].copy()
    a[['object_id','tile']].to_csv(packet/'ids.csv',index=False)
    d=pd.concat([x for j,b,x in ready() if j<224],ignore_index=True)
    assert set(d.object_id)==set(a.object_id)
    d.to_csv(packet/'exposures.csv.gz',index=False)
    z=pd.concat([pd.read_csv(p) for p in (drift/'jpl').glob('*.csv')],ignore_index=True)
    z[z.object_id.isin(a.object_id)][['object_id','image_id','label','jplra','jpldec']].to_csv(packet/'ephemerides.csv',index=False)
def run(live=False):
    a=pd.read_csv(packet/'ids.csv')
    d=pd.read_csv(packet/'exposures.csv.gz')
    x=measure(d)
    print('master',len(a),'exposures',len(d),'usable',len(x))
    t=fit(x,a)
    q=tabulate([t])
    z=pd.read_csv(packet/'ephemerides.csv')
    assert set(q.object_id)==set(z.object_id)
    print('measured',len(z),'dates',z.image_id.nunique())
    for obj,g in z.groupby('object_id'):
        y=x[x.object_id==obj]
        w=y.merge(g,on=['object_id','image_id'],validate='one_to_one')
        assert len(y)==len(g)==len(w)
        h=AS*norm(vec(w.ra,w.dec)-vec(w.jplra,w.jpldec))
        label=str(g.label.iloc[0])
        print(obj,label,len(h),np.round([np.median(h),max(h)],4))
        if live:
            p=drift/'reload';p.mkdir(exist_ok=True,parents=True)
            if stop():return
            one(y,label,p)
            time.sleep(50)
    m=pd.read_csv('measurements/nereid-sky.csv')
    n=fit(measure(m),m[['object_id']].drop_duplicates().assign(tile=-1))
    b=tabulate([n])
    print('positive control')
    print(b[['object_id','n','span','sig','vx','vy','lo','hi']].round(3).to_string(index=False))
    assert 2012214173 in b.object_id.to_list()
if __name__=='__main__':run()
