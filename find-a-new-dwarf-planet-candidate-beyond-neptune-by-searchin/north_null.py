"""Repeat the deep-field test after displacing only the additional detection."""
from north_search import *
from north_check import saved,cols
from ztf_extra import offsets
from dense_validation import holdout
from pixels import project,unproject


def one_field(r,exp,dense=True):
    path=(base/'dense' if dense else out)/f'{r.tile:03d}'
    center=r.ra,r.dec
    q=sample(pd.read_csv(base/f'{r.tile:03d}.csv.gz'),exp)
    if dense:q=isolated(q)
    s=pd.read_csv(path/'seeds.csv.gz')
    h=pd.read_csv(path/'offsets.csv')
    results=[]
    seen=set()
    for x in h.sort_values('sep').itertuples():
        if (ROOT/'halt').exists():raise RuntimeError('paused')
        seed=s.iloc[x.trial]
        idx=seed[keys].values.astype(int).tolist()+[x.member]
        assert q.id.iloc[x.member]==x.id
        assert set(q.id.to_numpy()[idx[:4]])==set(seed.ids.split())
        label=tuple(sorted(idx))+(x.control,)
        if label in seen:continue
        seen.add(label)
        a=q.iloc[idx].copy()
        xy=project(a[['ra','dec']].values[-1:],center)-offsets[x.control]
        a.loc[x.member,['ra','dec']]=unproject(xy,center)[0]
        a=a.sort_values('mjd')
        try:
            t=holdout(a,seed.epoch,seed[cols].values.astype(float))
        except (ValueError,np.linalg.LinAlgError):t={}
        results.append(dict(tile=r.tile,ctrl=x.control,trial=x.trial,extra=x.id,sep=x.sep,rms=t.get('rms',np.nan),
              hold=t.get('hold',np.nan),distance=t.get('r',np.nan),H=t.get('H',np.nan)))
    a=pd.DataFrame(results)
    a.to_csv(path/'repeats.csv',index=False)
    print('field',r.tile,len(a),'passes',a[a.hold<1].groupby('ctrl').size().to_dict(),flush=True)
    return a


def run(wide=False):
    ex=all_visits()
    if wide:
        parts=[one_field(r,ex,False) for r in fields().itertuples() if r.tile in [16,27]]
    else:parts=[one_field(r,ex) for r in fields().iloc[:6].itertuples() if r.tile!=4]
    a=pd.concat(parts,ignore_index=True)
    a.to_csv(saved/('outer-controls.csv' if wide else 'highlat-controls.csv'),index=False)
    print(a[a.hold<1].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wide',action='store_true')
    run(p.parse_args().wide)
