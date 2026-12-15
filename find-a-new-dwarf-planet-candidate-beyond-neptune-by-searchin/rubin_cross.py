"""Pair a new multi-exposure visit with two earlier nights from DAD or the ITF."""
from rubin_rate import *
from dad_links import archive,match,base as dad
from dad_validate import integrate,extend


def cross(w,data,records,gap):
    w.mkdir(exist_ok=True,parents=True)
    old=archive()
    other=pd.read_csv(dad/'ranges.csv')
    pool=other[(~other.itf)&(other.rmax>29)&(other.rms<.45)].copy()
    before=len(old)+len(pool)
    s=pd.concat([old,pool,data],ignore_index=True)
    s['hours']=s.hours.clip(lower=.002)
    assert len(data)==len(records)
    entries={before+i:r for i,r in enumerate(records)}
    z=match(w,s,before,gap)
    if z is None or not len(z):return
    fits=integrate(w,z,s,'recent'+w.name,entries)
    if fits is None:return
    print(fits.nsmallest(6,'rms')[['seed','rms','r','H','q','inc']].round(3).to_string(index=False))
    if len(fits)<23000:extend(w,fits,z,s)


def run(first,gap,start):
    x,z,d=survey(first,look=False)
    x=x[x.eligible&(x.signif>1.6)&(x.mag-10*np.log10(x.rmax.clip(lower=1.))<7.1)].copy()
    q=d.groupby('oid')
    x=x[x.name.map({str(k):v for k,v in q.tile.min().items()})>=start]
    records=[]
    for u in x.itertuples():
        h=q.get_group(int(u.name))
        records.append([('R'+str(r.measurement_id),r.utc,r.ra,r.dec,'X05',r.V,u.name) for r in h.itertuples()])
    print('testing',len(records),'groups',sum(map(len,records)),'detections',flush=True)
    if not records:return
    cross(base/f'cross-{start}-{first}-{gap}',x,records,gap)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=18)
    p.add_argument('--gap',type=int,default=90)
    p.add_argument('--start',type=int,default=0)
    a=p.parse_args()
    run(a.first,a.gap,a.start)
