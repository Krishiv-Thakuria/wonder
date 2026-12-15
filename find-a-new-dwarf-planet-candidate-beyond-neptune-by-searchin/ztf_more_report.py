"""Reproduce four image tests, the independent dates and the following season."""
from ztf_verify import check
import ztf_hold,ztf_later
from ztf_paths import fit,saved,pd,cases
from sky import vec,norm,AS

def report():
    for k in cases:
        fit1=fit(k)
        x=pd.read_csv(saved/f'irsa-{k}-plan.csv')
        p=fit1.predict(x.mjd.values,'I41')[0]
        assert max(norm(vec(*p.T)-vec(x.lon,x.lat))*AS)<.03
        check(k)
    ztf_hold.replay()
    ztf_later.review()
    a=pd.read_csv(saved/'irsa-701-added.csv')
    print('following season injection passes',a[a.score>5].groupby('mag').size().to_dict())
    z=pd.read_csv(saved/'irsa-70-new-plan.csv')
    p=pd.read_csv(saved/'irsa-701-plan.csv')
    assert z.date.max()<p.date.min()-90

if __name__=='__main__':report()
