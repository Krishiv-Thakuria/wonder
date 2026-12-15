"""Test W84-based triples against other nights from Palomar."""
from decam_fourth import *
def check(last):
    p,s,v=inputs()
    folder=out/'pal'
    fn=build(folder)
    for i in range(last):
        flag=folder/f'{i:03d}.json'
        if flag.exists():continue
        if (ROOT/'halt').exists() or (out/'halt').exists():break
        r=zm.grid()[i]
        ok=(norm(v[s.index]-vec(*r[:2]))*AS<21*3600)&(s.V<22.85)
        if not ok.any():continue
        if not (zm.dest/f'{i:03d}'/'stats.json').exists() or not zm.path(zm.query(*r)).exists():continue
        part=s[ok].copy().reset_index(drop=True)
        d=zm.data(i)
        if not len(d):continue
        q,tot=match(fn,d,part,(*r[:2],r[2]+.025),folder,window=6600.,station='I41',seeds=p)
        counts=[0]*9
        if len(q):
            q['trial']=part.trial.to_numpy()[q.trial]
            q=q[q.sep<2.2].copy()
            if len(q):
                counts=q.groupby('control').size().reindex(range(9),fill_value=0).to_list()
                for key in ['ra','dec','mjd','ndet','deltajd']:
                    q[key]=d[key].to_numpy()[q.member]
                q.to_csv(folder/f'{i:03d}.csv',index=False)
        print(i,len(part),len(d),tot.tolist(),counts,flush=True)
        flag.write_text(json.dumps(dict(field=i,n=len(d),trials=len(part),counts=tot.tolist(),hits=counts)))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--last',type=int,default=165)
    check(a.parse_args().last)
