"""Locate stack sources at the positions of candidate PS1 mean-object groups."""
from pan_review import *
from pan_single import url
from survey_api import write
from io import BytesIO


def test(i,k):
    w=out/f'{i:03d}'
    d=pd.read_csv(w/f'pan-{i}-{k}-means.csv')
    paths=[]
    for r in d.itertuples():
        if (ROOT/'halt').exists() or (out/'stop').exists():return
        cache=w/f'{r.id}-stack.csv.gz'
        if not cache.exists():
            u=requests.get(url+'stack.csv',params=dict(ra=r.ra,dec=r.dec,radius=.003,pagesize=3000),timeout=(25,160))
            u.raise_for_status()
            if len(u.content)>8000000 or not u.content.endswith(b'\n'):raise ValueError('check response')
            write(cache,u.content)
            time.sleep(12)
        x=pd.read_csv(cache)
        x=x[x.raStack.between(0,360)&x.decStack.between(-90,90)].copy()
        if not len(x):
            print('empty',r.id,flush=True)
            continue
        x['sep']=AS*norm(vec(x.raStack,x.decStack)-vec(r.ra,r.dec))
        x['anchor']=r.id
        columns=['anchor','objID','raStack','decStack','sep']+[b+'PSFMag' for b in 'grizy']
        z=x.nsmallest(3,'sep')[columns]
        print(i,k,r.id,z.round(4).iloc[0].to_dict(),flush=True)
        paths.append(z)
        pd.concat(paths,ignore_index=True).to_csv(w/f'pan-{i}-{k}-stack.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('cases',nargs='+',type=int)
    a=p.parse_args()
    for k in a.cases:test(a.tile,k)
