"""Regenerate eligible PS1 control orbits from the original catalog timestamps."""
from pan_refit import *
def update(save=False):
    for i in [0,1,2,5]:
        tag='pan-'+str(i)+'-0'
        p=pd.read_csv(saved/(tag+'-means.csv'))
        d=pd.read_csv(saved/(tag+'-detections.csv'))
        s=pd.read_csv(saved/(tag+'-state.csv')).iloc[0]
        old=pd.read_csv(saved/(tag+'-dates.csv'))
        t,x,b,f=solve(s,p,d,convert_time=True)
        assert (x.detectID.to_numpy()==old.detectID.to_numpy()).all()
        assert np.allclose((x.obsTime-x.mjd)*86400,np.where(x.mjd<56109,34.,35.))
        print('control',i,len(x),f.rms,x.season_error.max(),max(abs(x.season_error.values-old.season_error.values)),flush=True)
        if save:
            x.to_csv(saved/(tag+'-dates.csv'),index=False)
            if len(b):b.to_csv(saved/(tag+'-motion.csv'),index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--save',action='store_true')
    update(p.parse_args().save)
