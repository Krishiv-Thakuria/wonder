"""Estimate sensitivity on withheld frames by adding a 5.66 e-/s source at fixed offsets."""
from k2_349 import *
def experiment(g):
    assert g in ('I','J','K','M')
    rect=np.s_[404:916,140:652] if g in 'IJ' else np.s_[532:1044,268:908]
    f=Field(paths=names(g),rect=rect,curve=spline())
    assert len(f.t)==len(names(g))
    xy=coords(f,nominal(),spline())
    shifts=np.mgrid[-4:5,-4:5].reshape(2,-1).T*10.
    moves=xy+shifts[None]
    print(g,'relative extent',moves.min(axis=(0,1)),moves.max(axis=(0,1)),flush=True)
    assert (moves.min(axis=(0,1))>=6.).all() and (moves.max(axis=(0,1))<=np.array(f.a.shape[:0:-1])-7.).all()
    rate=pd.read_csv(target/'scales.csv').rate.iloc[0]
    arrays={}
    for kind,flux in [('raw',0.),('added',rate)]:
        if stop():raise SystemExit
        cube=f.a if flux==0. else f.inject(moves,np.full(len(shifts),flux))
        p,q,_=process(cube,9)
        _,_,v,w=sample(p,q,moves)
        arrays[kind+'_v']=v
        arrays[kind+'_w']=w
    np.savez_compressed(deep/('sensitivity-'+g+'.npz'),t=f.t,xy=xy+[f.x,f.y],rate=rate,
                        shifts=shifts,**arrays)
def report_test(groups,folder=target):
    d={}
    for g in groups:
        with np.load(folder/('sensitivity-'+g+'.npz'),allow_pickle=False) as r:
            for key in ['raw_v','raw_w','added_v','added_w']:d.setdefault(key,[]).append(r[key])
            assert np.all(r['shifts'][40]==0.)
            shifts=r['shifts']
    out=pd.DataFrame(shifts,columns=['dx','dy'])
    for kind in ['raw','added']:
        v=np.vstack(d[kind+'_v'])
        w=np.vstack(d[kind+'_w'])
        score=(np.clip(v,-4.5,4.5)*w).sum(axis=0)/np.maximum(norm(w.T),1.e-6)
        out[kind]=score
        out[kind+'_n']=(w>.01).sum(axis=0)
    valid=out[(out.index!=40)&(out.raw_n>=13*len(groups))&(out.added_n>=13*len(groups))]
    print(groups,'nominal',out.loc[40,['raw','added']].to_numpy().round(3),
            'controls',len(valid),'median gain',round((valid.added-valid.raw).median(),3),flush=True)
    print('above 2/3/4',[(sum(valid.raw>cut),sum(valid.added>cut)) for cut in (2.,3.,4.)],
          'added <= nominal',sum(valid.added<=out.raw[40]),flush=True)
    print('quantiles .1,.5,.9',valid[['raw','added']].quantile([.1,.5,.9]).round(3),flush=True)
    return out
def run(g):
    experiment(g)
    result=report_test(g,deep)
    if (deep/('scores-'+g+'.csv')).is_file():
        d=pd.read_csv(deep/('scores-'+g+'.csv'))
        expected=d.loc[d.trial==349,g].iat[0]
        print('full field score',round(expected,4),'difference',round(result.raw[40]-expected,6),flush=True)
        assert abs(result.raw[40]-expected)<.003
if __name__=='__main__':
    if '--measure' in sys.argv:
        for g in sys.argv[1]:run(g)
    else:
        for groups in sys.argv[1:]:report_test(groups)
