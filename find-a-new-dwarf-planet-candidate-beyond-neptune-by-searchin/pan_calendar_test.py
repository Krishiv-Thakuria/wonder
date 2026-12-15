"""Repeat the astrometric, held-night and injected-source comparisons."""
from pan_calendar_images import config,fit,saved,pd,cases,np
from ztf_verify import check
from pan_review import review
from sky import vec,norm,AS
def run():
    for key in (1021,463):
        config(key,False)
        i,k=cases[key][:2]
        result=review(i,k,None,False)
        h=pd.read_csv(saved/f'pan-{i}-{k}-timestamps.csv')
        d=pd.read_csv(saved/f'pan-{i}-{k}-means.csv')
        assert sum(d.nDetections)==len(h)
        g=fit(key)
        print('measurements',len(h),'retained',sum(h.used),'times',h.mjd.nunique(),'mean-distance orbit',i,k)
        assert abs(result['rms']-g.rms)<.0001
        plan=pd.read_csv(saved/f'irsa-{key}-plan.csv')
        p=g.predict(plan.mjd.to_numpy(),'I41')[0]
        miss=AS*norm(vec(*p.T)-vec(plan.lon,plan.lat))
        print('plan agreement',max(miss),'major sigma range',min(plan.sigma),max(plan.sigma))
        assert max(miss)<.03 and min(plan.mjd)>max(h.mjd)
        check(key)
if __name__=='__main__':run()
