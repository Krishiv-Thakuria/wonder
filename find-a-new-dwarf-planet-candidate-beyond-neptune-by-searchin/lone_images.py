"""Test the remaining large-perihelion short-gap candidates at all stations."""
from sky import DATA
from survivor_ps1 import run
from survivor_refs import score
import pandas as pd,numpy as np,argparse,time

tag='near_lone_short'
def select():
    p=DATA/tag
    d=pd.read_csv(p/'checks.csv')
    b=pd.read_csv(p/'independent.csv')
    group=d.groupby('seed').agg(score=('score','max'),key=('key','first'))
    q=b.query('held<.5 and joint<.3 and max90<2 and a>0 and radius>28').merge(group,on='seed')
    rest=q[q.score<=4].sort_values('held').drop_duplicates('key')
    print('vetted',len(q),'high scores',sum(q.score>4),'other sets',len(rest),flush=True)
    u=rest[rest.q>24].copy()
    print('larger q',len(u),flush=True)
    print(u[['seed','points','years','H','q','inc','labels','other']].round(3).to_string(index=False),flush=True)
    return u

def station705(u):
    p=DATA/tag
    d=pd.read_csv(p/'sources.csv',dtype={'name':str,'code':str})
    t=d[d.seed.isin(u.seed)&(d.code=='705')].drop_duplicates(['seed','name'])
    out=[]
    for r in t.itertuples():
        rec=dict(seed=r.seed,name=r.name,ra=r.ra,dec=r.dec)
        try:
            info=score('sky-%.6f-%+.6f'%(r.ra,r.dec),[r.ra,r.dec])
            rec.update(info)
        except Exception as e:
            print(r.seed,r.name,'unavailable',type(e).__name__,flush=True)
            time.sleep(5)
        print(r.seed,r.name,round(rec.get('score',np.nan),3),flush=True)
        out.append(rec)
        pd.DataFrame(out).to_csv(p/'station705.csv',index=False)

if __name__=='__main__':
    opt=argparse.ArgumentParser()
    opt.add_argument('--stage',choices=['both','references','stack'],default='both')
    args=opt.parse_args()
    u=select()
    if args.stage!='stack':station705(u)
    if args.stage!='references':run([(tag,int(i)) for i in u.seed],limit=48)
