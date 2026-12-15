"""Freeze and rerun the two-scan motion test on the first six Stripe 82 fields."""
from stripe_pairs import *
from stripe_scan import fields
from stripe_recover import grid
from stripe_search import Fit,state
from pathlib import Path

saved=Path('measurements')


def freeze():
    inputs=[]
    controls=[]
    stats=[]
    for i,field in enumerate(list(fields())[:6]):
        q=folder/f'{i:03d}'
        s=json.loads((q/'stats.json').read_text())
        f=folder/'search'/q.name
        r=json.loads((f/'stats.json').read_text())
        s.update(quad=r['groups'],three=r['seeds'],five=r['results'])
        stats.append(s)
        z=prepare(best(*field))
        inputs.append(measurable(z).assign(tile=i))
        if (f/'controls.csv').exists():controls.append(pd.read_csv(f/'controls.csv').assign(tile=i))
    pd.concat(inputs).to_csv(saved/'sloan-motion.csv',index=False)
    pd.concat(controls).to_csv(saved/'sloan-controls.csv',index=False)
    pd.DataFrame(stats).to_csv(saved/'sloan-counts.csv',index=False)
    bot=[]
    target=pd.read_csv(out/'005'/'pairs.csv').sort_values('days').iloc[0]
    for p in sorted((out/'005').glob('S*.txt')):
        if p.stem not in (target['first'],target['last']):continue
        for line in p.read_text().splitlines():
            if line.startswith('#') or '|' not in line:continue
            v=[c.strip() for c in line.split('|')]
            bot.append(dict(id=p.stem,name=v[1],number=v[0],kind=v[4],V=v[5],sigma=v[6],sep=v[7],distance=v[11]))
    pd.DataFrame(bot).to_csv(saved/'sloan-foreground.csv',index=False)
    stack=pd.read_csv(out/'001'/'S1237656568116412753-stack.csv')
    stack.to_csv(saved/'sloan-stack.csv',index=False)


def report():
    inputs=pd.read_csv(saved/'sloan-motion.csv')
    control=pd.read_csv(saved/'sloan-controls.csv')
    stats=pd.read_csv(saved/'sloan-counts.csv')
    bot=pd.read_csv(saved/'sloan-foreground.csv')
    stack=pd.read_csv(saved/'sloan-stack.csv')
    cat=Catalog()
    print(stats[['rows','kept','quad','three','five']].sum().to_dict(),'rate sample',len(inputs))
    errors=[]
    for name,g in control.groupby('name'):
        k=np.flatnonzero(cat.name==name).item()
        f=Fit(g.mjd.values,site,g.ra.values,g.dec.values,.15,epoch=cat.t[k])
        v=f.evaluate(state(cat,k),f.t,f.obs)[0]
        sep=AS*norm(v-f.v)
        errors.extend(sep)
        print(name,len(g),'arcsec',np.round(sep,4))
    print('positions',len(errors),'objects',control.name.nunique(),'max',max(errors),flush=True)
    trials=[]
    counts=[]
    for i,d in inputs.groupby('tile'):
        s=stats.loc[stats.tile==i].iloc[0]
        p,c=paired(d,(s.ra,s.dec))
        counts.append(c)
        if len(p):trials.append(p.assign(tile=i))
    print('pair counts',np.sum(counts,axis=0))
    a=pd.concat(trials,ignore_index=True)
    for _,r in a.iterrows():
        x=inputs[inputs.id.isin([r['first'],r['last']])].copy()
        print('pair',r.tile,round(r.days,3),'rate residual',round(r.score,4),flush=True)
        arc,st=grid(x)
        sep=AS*norm(vec(stack.raStack,stack.decStack)-vec(r.ra,r.dec))
        if sep.min()<1:print('PS1 source',round(sep.min(),4),'arcsec',flush=True)
        print('control',control[control.id.isin(x.id)].name.unique())
        if x.id.isin(bot.id).any():print(bot[bot.id.isin(x.id)].to_string(index=False))
    assert len(a)==4 and len(bot)==2 and bot.name.nunique()==1


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    report()
