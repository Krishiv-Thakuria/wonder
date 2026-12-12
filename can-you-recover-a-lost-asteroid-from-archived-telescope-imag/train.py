import csv,json,time
from pathlib import Path
import numpy as np
from history import historic
from orbit import Model,Time,initial,elements,offset,EPOCH
from measure import measure,difference
from screen import cache

HERE=Path('evidence');HERE.mkdir(exist_ok=True)
def writecsv(name,rows):
    with (HERE/name).open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def loadjson(name):return json.loads((HERE/name).read_text())
def savejson(name,value): (HERE/name).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
def observations():
    original=historic('2022 OC');ids=loadjson('baseline.json')['obsids']; keep={r['obsid']:r for r in original}
    return [dict(obsid=i,jd=float(Time(keep[i]['obstime']).jd),ra=float(keep[i]['ra']),dec=float(keep[i]['dec']),stn=keep[i]['stn'],sigma=.50) for i in ids]

def split():
    frames=loadjson('exposures.json');return [[h for h in frames if h['training']==v] for v in (True,False)]

def rms(res):return float(np.sqrt(np.mean(np.sum(res**2,axis=1))))

def report(state,cov):
    clones=np.random.default_rng(20220719).multivariate_normal(state,cov,size=2000,method='cholesky')
    return dict(epoch_tdb=EPOCH,state_au_au_per_day=state.tolist(),covariance=cov.tolist(),element_order=['a_au','e','i_deg','node_deg','peri_deg','M_deg'],elements=elements(state).tolist(),element_sd=np.std([elements(c) for c in clones],axis=0).tolist())

def acquire(h):
    for attempt in range(3):
        try: return difference(h)
        except Exception:
            if attempt==2:raise
            time.sleep(3*(attempt+1))

def train():
    old=observations();seed=initial(loadjson('baseline.json')['orbit']); known,blind=split();trainrows=[]
    for h in known:
        if not (cache/(h['filefracday']+'.ref.fits')).exists():time.sleep(1)
        r=measure(h,acquire(h),[h['ra'],h['dec']]);assert r is not None,h['filefracday'];trainrows.append(r)
    writecsv('training.csv',trainrows)
    obs=old+trainrows;model=Model(obs);state,cov,res=model.fit(seed,obs);test=Model([dict(h,stn='I41') for h in blind]);pred=test.predict(state);jac=test.jac(state)
    original=test.predict(seed);baseline=[[h['ra'],h['dec']] for h in blind];check=offset(original,baseline)
    assert np.max(np.linalg.norm(check,axis=1))<.1
    doc=report(state,cov);doc.update(history_rms=rms(res[:len(old)]),ztf_rms=rms(res[len(old):]),seed_vs_horizons_max_arcsec=float(np.max(np.linalg.norm(check,axis=1))))
    print('elements',doc['elements'],'sd',doc['element_sd']);print('MPC rms, training rms',doc['history_rms'],doc['ztf_rms']);print('training residuals',np.round(res[len(old):],3))
    savejson('fit.json',doc); rows=[]
    for h,pos,J in zip(blind,pred,jac):
        co=J@cov@J.T; s=np.sqrt(np.linalg.eigvalsh(co)); shift=offset(pos,[h['ra'],h['dec']]); row=dict(ff=h['filefracday'],jd=h['jd'],pred_ra=float(pos[0]),pred_dec=float(pos[1]),east_change=float(shift[0]),north_change=float(shift[1]),sd_major=float(s[1]),sd_minor=float(s[0]),cov_ee=co[0,0],cov_en=co[0,1],cov_nn=co[1,1]);rows.append(row)
        print(row['ff'],np.round(shift,2),np.round(s,2))
    writecsv('predictions.csv',rows)
if __name__=='__main__':train()
