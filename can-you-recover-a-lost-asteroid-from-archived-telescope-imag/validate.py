"""One pass over every reserved exposure, using only frozen predictions."""
from train import *

def predictions():
    with open(HERE/'predictions.csv') as f:return {r['ff']:r for r in csv.DictReader(f)}

def gate(r):return max(1.5,3*np.hypot(float(r['sd_major']),.25))

def assess(h,r,p):
    pos=[float(r['pred_ra']),float(r['pred_dec'])]; radius=gate(r)
    row=dict(ff=r['ff'],jd=h['jd'],utc=h['obsdate'][:19],band=h['filtercode'],gate=radius,status='miss')
    fit=measure(h,p,pos,limit=radius,minsig=5.0)
    if fit:
        row.update(fit);row['status']='hit';row['old_err']=float(np.linalg.norm(offset([fit['ra'],fit['dec']],[h['ra'],h['dec']])))
        co=np.array([[float(r['cov_ee']),float(r['cov_en'])],[float(r['cov_en']),float(r['cov_nn'])]])+np.eye(2)*.25**2
        en=np.array([fit['dE'],fit['dN']]);row['mahal']=float(np.sqrt(en@np.linalg.solve(co,en)))
    return row

def validate():
    table=predictions();result=[]
    for h in split()[1]:
        r=table[h['filefracday']];assert abs(float(r['jd'])-h['jd'])<1e-8
        if not (cache/(h['filefracday']+'.ref.fits')).exists():time.sleep(1)
        p=acquire(h);row=assess(h,r,p);result.append(row)
        print(row['ff'],row['status'],*[round(row.get(k,-1),3) for k in ['sn','dE','dN','err','old_err','mahal','gate']],flush=True)
    keys=list(dict.fromkeys(k for r in result for k in r));writecsv('validation.csv',[{k:r.get(k,'') for k in keys} for r in result])
    hits=[r for r in result if r['status']=='hit'];print('hits',len(hits),'of',len(result))
    for key in ['err','old_err']:
        errors=np.array([r[key] for r in hits]);print(key,'median, rms, maximum',np.median(errors),np.sqrt(np.mean(errors**2)),np.max(errors))
if __name__=='__main__': validate()
