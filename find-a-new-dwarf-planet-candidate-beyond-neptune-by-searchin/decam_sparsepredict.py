"""Assess the four sparse fits with tail probability >0.01 on the original measurements."""
from decam_colorblind import *
from decam_colorsparse import folder
def tracks():
    for i in [22,26]:
        w=folder/f'{i:03d}'
        for root in [w,w/'follow']:
            if not (root/'tests.csv').exists():continue
            t=pd.read_csv(root/'tests.csv')
            for r in t[(t.p>.01)&(t.H<5.5)].sort_values('H').itertuples():yield i,root,r.trial
def live():
    ex=all_visits()
    for i,w,j in tracks():
        u=w/f'independent-{j}'
        u.mkdir(exist_ok=True)
        p=forecast(w,j,ex).drop_duplicates('night')
        p.to_csv(u/'plan.csv',index=False)
        b=pd.read_csv(w/'four.csv').iloc[j]
        y=pd.read_csv(w/'positions.csv.gz')
        a=y[y.id.isin(b.ids.split())]
        print(i,j,'other dates',len(p),flush=True)
        for start in range(0,len(p),16):
            t=p.iloc[start:start+16]
            x=t.assign(ra=t.pra,dec=t.pdec)
            if start==0:x=pd.concat([a[['ra','dec']],x],ignore_index=True)
            f=u/f'objects-{start}.csv.gz'
            new=not f.exists()
            z=retrieve(x,f,.0044)
            if start==0 and len(z):
                stable=z[z.deltamjd>10]
                if len(stable):
                    print(neighbors(stable,a)[['id','fixed','sepstar','deltamjd','rmag']].round(4).to_string(index=False),flush=True)
            x=t.assign(ra=t.pra,dec=t.pdec)
            compare(x,z)
            if new:time.sleep(77)
if __name__=='__main__':live()
