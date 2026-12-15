"""Replay both five-night PTF fits and their independent image tests."""
from ptf_mixed import *
import vst_stack as stack
def freeze():
    shutil.copyfile(sky/'107.csv.gz',saved/'palomar-107.csv.gz')
    for name in ('used','confirmed'):
        shutil.copyfile(sky/'107'/(name+'.csv'),saved/f'palomar-107-{name}.csv')
    for key in (107000,107001):
        w=sky/'independent'/str(key)
        shutil.copyfile(w/'scores.npz',saved/f'palomar-{key}.npz')
        for name in ('ordered','measured'):
            pd.read_csv(w/(name+'.csv')).head(21).to_csv(saved/f'palomar-{key}-{name}.csv',index=False)

def verify():
    d=pd.read_csv(saved/'palomar-107-used.csv')
    frames=set()
    for _,row in pd.read_csv(saved/'palomar-107-confirmed.csv').iterrows():
        a=d[d.case==row.case]
        key=107000+int(row.case)
        f=Fit(a.mjd,site,a.ra,a.dec,.26,epoch=row.epoch,limits=(54500.,62000.)).solve(row[cols].values.astype(float))
        assert abs(f.rms-row.rms)<.0001
        print('orbit',key,'r',row.r,'V',row.V,'rms',f.rms,'span',row.span,'H',row.H,flush=True)
        plan=pd.read_csv(saved/f'palomar-{key}-ordered.csv')
        pos,c,_=f.predict(plan.mjd.to_numpy(),'F51')
        errors=AS*norm(vec(*pos.T)-vec(plan.pred_ra,plan.pred_dec))
        assert max(errors)<.003
        assert len(plan)==21 and plan.mjd.astype(int).nunique()==21
        t=pd.read_csv(saved/f'palomar-{key}-measured.csv')
        assert set(t.shortname)<=set(plan.shortname)
        print('test V',max(a.V),'exposures',len(plan),'usable',len(t),'sky cells',t.shortname.nunique())
        frames.update(t.filename)
        with np.load(saved/f'palomar-{key}.npz') as archive:
            score,planted,pick=[archive[k] for k in ('z','planted','pick')]
        stack.report(key,t,score,planted,pick)
    print('distinct usable images',len(frames))
def rerun():
    old=ptf_link.sky,ptf_repeat.sky
    with tempfile.TemporaryDirectory() as tmp:
        try:
            loc=Path(tmp)
            ptf_link.sky=ptf_repeat.sky=loc
            shutil.copyfile(saved/'palomar-107.csv.gz',loc/'107.csv.gz')
            screen(107,build(loc))
            info=test(107,make_predictor(loc),Catalog())
            print(info)
            assert info['counts']==[3,6,6,2,9,1,2,3,8] and info['passed']==2
            assert sorted(pd.read_csv(loc/'107/used.csv').sid)==sorted(pd.read_csv(saved/'palomar-107-used.csv').sid)
        finally:ptf_link.sky,ptf_repeat.sky=old
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--search',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    verify()
    if a.search:rerun()
