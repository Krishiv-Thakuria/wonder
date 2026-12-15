"""Validate the grouped-catalog PS1 pilot without using names in candidate generation."""
import argparse,json,shutil
from pan_fields import controls,dest
from pan_search import out
from pan_refit import saved,run,pd,np


def freeze():
    q=[]
    for i in range(len(controls)):
        a=json.loads((dest/f'{i:03d}'/'stats.json').read_text())
        w=out/f'{i:03d}'
        b=json.loads((w/'stats.json').read_text())
        for k in ['hits','window','edge']:
            v=b.pop(k)
            b.update({k+str(j):u for j,u in enumerate(v)})
        q.append(dict(a,**b))
        if b['results']:
            assert b['results']==1
            for key in ['detections','means','state','motion','dates']:
                name=f'pan-{i}-0-'+key+'.csv'
                shutil.copyfile(w/name,saved/name)
    pd.DataFrame(q).to_csv(saved/'pan-control-fields.csv',index=False)


def report():
    a=pd.read_csv(saved/'pan-control-fields.csv')
    print(a[['tile','name','raw','kept','control','dates','initial','groups','refined','results']].to_string(index=False))
    print('total',a[['raw','kept','initial','edge5','colors','refined','tested','results']].sum().to_dict())
    total=0
    for i in a[a.results>0].tile:
        t,x,b,f=run(i)
        total+=len(x)
        print('span',round(np.ptp(x.mjd),2))
    print('retained measurements',total)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    report()
