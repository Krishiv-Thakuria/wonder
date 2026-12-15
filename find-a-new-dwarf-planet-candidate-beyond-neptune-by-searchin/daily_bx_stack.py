"""Force PS1 images on dates omitted from the BX15 orbital fit."""
from daily_bx_report import *
import vst_stack as stack
def run(freeze=False,all_dates=False):
    b,z,g,a,s=load(False)
    path=root/'2019_BX15'
    plan=pd.read_csv(dest/'bx-plan.csv')
    key=1915
    if not all_dates:
        plan=plan[~plan.day.isin(s.obsTime.astype(int))].copy()
        g=fit(b,z,s)
        key=1916
    stem='bx-stack-'+str(key)
    if freeze:
        stack.orbit=lambda k:(path,g)
        stack.base=root
        stack.vref[key]=22.12
        result=stack.experiment(key,len(plan),plan=plan,save=False)
        if result is None:return
        d,q,v,pick=result
        d.to_csv(dest/(stem+'.csv'),index=False)
        np.savez_compressed(dest/(stem+'.npz'),z=q.astype('f4'),injected=v.astype('f4'),pick=pick)
    d=pd.read_csv(dest/(stem+'.csv'))
    assert set(d.shortname)<=set(plan.shortname)
    if not all_dates:assert not set(d.utc.astype(int))&set(s.obsTime.astype(int))
    with np.load(dest/(stem+'.npz'),allow_pickle=False) as data:
        q,v,pick=[data[k] for k in ['z','injected','pick']]
    np.testing.assert_allclose(q[:,0,0],d.nominal,atol=.0001)
    rd,c,_=g.predict(d.utc.to_numpy(),'F51')
    print('predicted major axes',np.sqrt(np.linalg.eigvalsh(c)[:,1]).round(3))
    d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    scores=stack.report(key,d,q,v,pick)
    if not all_dates:
        use=d.utc.astype(int).to_numpy()!=55518
        print('also remove low-quality day 55518')
        stack.report(key,d[use],q[use],v[use],pick)
    if scores is not None:
        z=scores[0]
        print('fixed shifts at least as high',sum(z[1:,0]>=z[0,0]),'of',sum(np.isfinite(z[1:,0])))
        print(d[['utc','band','nominal','weight']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--both',action='store_true')
    x=p.parse_args()
    run(x.freeze)
    if x.both:run(x.freeze,True)
