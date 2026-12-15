"""Link small fields with no close broker matches to independent ZTF nights."""
import argparse,json,time
import numpy as np,pandas as pd
from sky import vec,norm,AS
from ztf_blind import output,fetch,select,root
from ztf_nightly import grid,positions,dest,get,query
from ztf_sweep import fields
from ztf_extra import match,build,keys,cols
from ztf_uncertainty import screen
from ztf_ellipse import evaluate,shifts

folder=root/'transfer'


def source(i):
    w=output/f'{i:03d}'
    a=pd.read_csv(w/'seeds.csv.gz')
    b,_=select(fetch(*fields()[i]))
    assert all(' '.join(x)==y for x,y in zip(b.id.to_numpy()[a[keys].values],a.ids))
    return a,b


def link(f,i,j,a,b,d,center,work,typed=False):
    start=time.monotonic()
    work.mkdir(exist_ok=True,parents=True)
    h,c=match(f,d,a,center,work,window=2600.,seeds=b)
    stat=dict(seed=i,target=j,trials=len(a),targets=len(d),tests=int(c[1]),
              coarse=len(h),screen=0,converged=0,hits=[0]*9)
    if len(h):
        if typed:
            mag=b.V.to_numpy()[a[keys].values[h.trial]]
            v=d.V.to_numpy()[h.member]
            h=h[np.ptp(np.column_stack([mag,v]),axis=1)<=1.35].reset_index(drop=True)
        if len(h):
            h=h.reset_index(drop=True)
            z=screen(a,b,d,h,floor=.24)
            take=(z.closest<6.)&(z.minor<3.)&(z.major<56.)
            stat['screen']=int(sum(take))
            tests=[]
            for y in h[take].itertuples():
                r=a.iloc[y.trial]
                x=b.iloc[r[keys].values.astype(int)]
                p=d.iloc[y.member]
                assert p.id==y.id
                try:rec=evaluate(r,x,p)
                except (ValueError,np.linalg.LinAlgError,OverflowError):continue
                tests.append(dict(seed=i,target=j,trial=y.trial,other=p.id,ids=r.ids,epoch=r.epoch,**rec))
            if tests:
                table=pd.DataFrame(tests)
                stat['converged']=len(table)
                ok=(table.a>0)&(table.q>8)&(table.rms<.34)&(table.minor<2)&(table.major<40)&(table.closest<3.)
                m=table[ok]
                stat['hits']=m.groupby('best').size().reindex(shifts,fill_value=0).to_list()
                table.to_csv(work/'orbits.csv',index=False)
                if len(m):
                    print('matches',m[['seed','target','trial','other','r','q','deviation','closest','best']].round(4).to_string(index=False),flush=True)
                    b[b.id.isin(' '.join(m.ids).split())].to_csv(work/'inside.csv',index=False)
                    d[d.id.isin(m.other)].to_csv(work/'targets.csv',index=False)
                    m.to_csv(work/'qualified.csv',index=False)
    tmp=work/'stats.tmp'
    tmp.write_text(json.dumps(stat))
    tmp.replace(work/'stats.json')
    print('done',i,j,len(a),len(d),stat['tests'],stat['coarse'],stat['screen'],stat['hits'],round(time.monotonic()-start,2),flush=True)


def run(minutes):
    f=build(folder,coarse=210.)
    deadline=time.monotonic()+60*minutes
    failed=set()
    while True:
        for i,field in enumerate(fields()):
            w=output/f'{i:03d}'
            if i<6 or not (w/'stats.json').exists() or not (w/'seeds.csv.gz').exists():continue
            a=None
            for j,center in enumerate(grid()):
                if j<6 or not (dest/f'{j:03d}'/'stats.json').exists():continue
                if norm(vec(*field[:2])-vec(*center[:2]))*AS>6.9*3600:continue
                if (root/'stop').exists() or (folder/'stop').exists():return
                work=folder/f'{i:03d}-{j:03d}'
                if (work/'stats.json').exists() or work in failed:continue
                if a is None:a,b=source(i)
                d=positions(get(query(*center)))
                try:link(f,i,j,a,b,d,center,work)
                except (RuntimeError,ValueError) as e:
                    print('fail',i,j,str(e)[:120],flush=True)
                    failed.add(work)
        if time.monotonic()>deadline:return
        time.sleep(55)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    run(p.parse_args().minutes)
