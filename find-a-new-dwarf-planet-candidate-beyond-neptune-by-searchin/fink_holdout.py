"""Test an exploratory Pan-STARRS peak on new exposures, freezing displacement."""
from fink_tests import associations,makefit,keys,footprints,retrieve,measure,np,pd,time
from second_stack import mode
from sky import elements
from verify_visits import residual

def run():
    stem,base,raw,ds,a,r=next(case for case in associations() if case[0]=='cone16_4320-9323')
    folder=base/stem
    f=makefit(a,r.epoch,r[keys].to_numpy(float))
    follow(f,a,folder,-2.825)
def follow(f,a,folder,shift):
    dest=folder/'holdout'
    dest.mkdir(exist_ok=True)
    before=pd.read_csv(folder/'requested.csv')
    f.state=f.state+shift*mode(f)
    print('displaced elements',elements(f.state),'residuals',residual(f,a),flush=True)
    data=footprints(f,dest)
    data=data[(data.badflag==0)&~data.filename.isin(before.filename)].copy()
    # A different skycell can contain the identical raw exposure.
    data=data[~data.mjd.round(5).isin(before.mjd.round(5))]
    data['priority']=data['filter'].map({'r':1,'i':1,'g':2,'z':3,'y':4}).fillna(5)
    data['same']=data.mjd.astype(int).isin(before.mjd.astype(int))
    data=data.sort_values(['same','priority','mjd'])
    data['repeat']=data.groupby(data.mjd.astype(int)).cumcount()
    d=data.sort_values(['same','repeat','priority','mjd']).head(52)
    print('selected',len(d),'new nights',len(np.unique(d.mjd[~d.same].astype(int))),flush=True)
    d.to_csv(dest/'requested.csv',index=False)
    for j,v in enumerate(d.itertuples()):
        try:retrieve(v,320,dest)
        except Exception as e:print('missing',j,type(e).__name__,flush=True);time.sleep(5)
        if j%10==9:print('received up to',j+1,flush=True)
    measure(f,d,dest,'holdout',np.array([0.]),{'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})

if __name__=='__main__':run()
