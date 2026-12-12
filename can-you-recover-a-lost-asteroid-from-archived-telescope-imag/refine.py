"""Post-validation orbit using each exposure once, with same-survey templates by default."""
from train import *
import sys

def refine(template='ZTF'):
    history=observations();test=list(csv.DictReader((HERE/'measured.csv').open()));train=list(csv.DictReader((HERE/'training.csv').open()));
    rows=train+[r for r in test if r['template']==template and r['status']=='hit'];rows.sort(key=lambda r:r['jd']);assert len({r['ff'] for r in rows})==len(rows)
    extra=[dict(stn='I41',**{k:float(r[k]) for k in ['jd','ra','dec','sigma']}) for r in rows];obs=history+extra
    seed=np.asarray(loadjson('fit.json')['state_au_au_per_day']); model=Model(obs);state,cov,res=model.fit(seed,obs);doc=report(state,cov)
    doc.update(ztf_n=len(rows),holdout_template=template,arc_days=extra[-1]['jd']-extra[0]['jd'],history_rms=rms(res[:len(history)]),ztf_rms=rms(res[len(history):]))
    print('refit',doc['elements'],doc['element_sd'],doc['ztf_rms'],doc['history_rms'],doc['arc_days']);savejson('refit-'+template+'.json',doc)
    values=[]
    for r,d in zip(rows,res[len(history):]):
        values.append(dict(ff=r['ff'],stn='I41',mid_utc=Time(float(r['jd']),format='jd').isot+'Z',ra_deg=r['ra'],dec_deg=r['dec'],sigma_arcsec=r['sigma'],filter=r['band'],oc_east=-d[0],oc_north=-d[1],radial=np.linalg.norm(d)))
    writecsv('astrometry-'+template+'.csv',values);print('max residual',max(values,key=lambda r:r['radial']))
if __name__=='__main__':refine(*sys.argv[1:])
