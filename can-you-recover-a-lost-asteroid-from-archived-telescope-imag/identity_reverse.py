"""Fit only ZTF sky positions. Check those solutions against the original MPC astrometry.

No use of the old elements, JPL ephemeris, or MPC observations for initialization
or differential corrections. The original selection of ZTF peaks used predictions
based on 2022 OC, so this is a conditional consistency check, not a blind discovery.
"""
import csv
import json
import numpy as np
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time
from astropy import units as u
from scipy.optimize import least_squares

from orbit import EPOCH, Model, offset, elements
from train import observations, rms
from identity_catalog import FRAMES, OUT

def sky_only_seed(ztf, distance):
    t = Time([r['jd'] for r in ztf],format='jd',scale='utc').tdb.jd-EPOCH
    a, d = np.radians([[r['ra'],r['dec']] for r in ztf]).T
    unit = np.column_stack((np.cos(a)*np.cos(d), np.sin(a)*np.cos(d), np.sin(d)))
    # Fit apparent direction and its slope at the reference time. The
    # initial line-of-sight velocity is zero, then all six parameters vary.
    sight, rate = np.polynomial.polynomial.polyfit(t, unit, 3)[:2]
    epoch = Time(EPOCH,format='jd',scale='tdb')
    earth = get_body_barycentric_posvel('earth',epoch)
    sun = get_body_barycentric_posvel('sun',epoch)
    pos = (earth[0]-sun[0]).xyz.to_value(u.au)
    vel = (earth[1]-sun[1]).xyz.to_value(u.au/u.day)
    return np.r_[pos+distance*sight, vel+distance*rate]

def get_solutions(ztf):
    model=Model(ztf)
    directions=np.array([[r['ra'],r['dec']] for r in ztf])
    def coarse(x):
        return offset(model.predict(x),directions).ravel()
    solutions=[]
    for distance in (0.3,0.6,1.0,1.5,2.0):
        try:
            # With all seeds initially far from the target, first minimize
            # unweighted angular errors. Then apply the original robust fit.
            start=least_squares(coarse,sky_only_seed(ztf,distance),method='lm',
                                x_scale='jac',max_nfev=80,ftol=1.e-7)
            state,cov,res=model.fit(start.x,ztf)
            print('seed',distance,'RMS',rms(res),'elements',elements(state),flush=True)
            solutions.append((distance,state,cov,res))
        except RuntimeError as e:
            print('seed',distance,str(e),flush=True)
    return solutions

def compare(name,ztf,solutions,historic,model):
    if not solutions: raise ValueError('all initializations failed')
    # Select on ZTF residuals alone. Original records are only used below.
    distance,state,cov,res=min(solutions,key=lambda s:rms(s[3]))
    pred=model.predict(state)
    obs=np.array([[r['ra'],r['dec']] for r in historic])
    residual=offset(obs,pred)
    radial=np.linalg.norm(residual,axis=1)
    jac=model.jac(state)
    majors=np.array([np.sqrt(np.linalg.eigvalsh(j@cov@j.T)[1]) for j in jac])
    out={'fit':name,'ztf_count':len(ztf),'seeds_au':[s[0] for s in solutions],
         'converged_a_au':[float(elements(s[1])[0]) for s in solutions],
         'ztf_rms_arcsec':rms(res),'elements_a_e_i_node_peri_M':elements(state).tolist(),
         'state':state.tolist(),'state_covariance':cov.tolist(),'epoch_tdb':EPOCH,
         'mpc_count':len(obs),'mpc_stations':len(set(r['stn'] for r in historic)),
         'mpc_median_arcsec':float(np.median(radial)), 'mpc_max_arcsec':float(radial.max()),
         'mpc_rms_arcsec':rms(residual),'mpc_within_1arcsec':int((radial<1).sum()),
         'mpc_within_2arcsec':int((radial<2).sum()),
         'median_prediction_major_sigma_arcsec':float(np.median(majors))}
    with (OUT/f'{name}-mpc.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['obsid','stn','jd_utc','mpc_ra_deg','mpc_dec_deg','pred_ra_deg','pred_dec_deg',
                    'oc_east_arcsec','oc_north_arcsec','radial_arcsec','pred_major_sigma_arcsec'])
        for row,p,delta,err,major in zip(historic,pred,residual,radial,majors):
            w.writerow([row[k] for k in ('obsid','stn','jd','ra','dec')]+[*p,*delta,err,major])
    print(name,out,flush=True)
    return out

def main():
    rows=[dict(jd=float(Time(r['mid_utc']).jd),ra=float(r['ra_deg']),dec=float(r['dec_deg']),
               sigma=float(r['sigma_arcsec']),stn=r['stn']) for r in FRAMES]
    groups={'ztf26':rows,
            'outer15':[r for r,frame in zip(rows,FRAMES) if frame['mid_utc'][:10]<'2022-07-14'
                       or frame['mid_utc'][:10]>'2022-07-26']}
    fits={key:get_solutions(group) for key,group in groups.items()}
    historic=observations()
    model=Model(historic)
    report=[compare(key,group,fits[key],historic,model) for key,group in groups.items()]
    (OUT/'reverse.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__': main()
