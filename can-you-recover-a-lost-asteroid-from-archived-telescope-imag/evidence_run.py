"""Evaluate the fixed experiment on cached files, writing an explicit coverage ledger."""
from controls import *
import ps1
from reference import reference,fetch
import sys

def files(h):
    return cache/(path(h).split('/')[-1]+'.cut.fits'),cache/(h['filefracday']+'.ref.fits'),cache/(h['filefracday']+'.ps1.fits')

def collect():
    # Supplementary pass uses PS1 for every available science cutout, even if the ZTF reference also exists.
    test=split()[1]; table=predictions();ledger=[];results=[];primary=[];supp=[]
    for h in test:
        f,g,p=files(h);key=h['filefracday'];r=table[key];row=dict(ff=key,utc_start=h['obsdate'],science=f.exists(),ztf_reference=g.exists(),ztf_test='unavailable',ps1_test='unavailable')
        if f.exists() and g.exists():
            hit=assess(h,r,difference(h));row['ztf_test']=hit['status'];results.append(dict(template='ZTF',**hit));primary.append(h)
        if f.exists() and not p.exists():
            try:ps1.ps1(h);time.sleep(1.)
            except Exception as error:print(key,'PS1 unavailable',error)
        if f.exists() and p.exists():
            hit=assess(h,r,ps1.products(h));row['ps1_test']=hit['status'];results.append(dict(template='PS1',**hit));supp.append(h)
        ledger.append(row)
    writecsv('coverage.csv',ledger); keys=list(dict.fromkeys(k for row in results for k in row));writecsv('measured.csv',[{k:r.get(k,'') for k in keys} for r in results]);
    stats={}
    for name,subset,fn in [('training',split()[0],difference),('primary',primary,difference),('supplementary',supp,ps1.products)]:
        if not subset:continue
        stats[name]=controls(name,subset,product_fn=fn)
    savejson('controls.json',stats)
    for r in results:print(r['ff'],r['template'],r['status'],*[round(r.get(k,-1),3) for k in ['sn','err','old_err','mahal']])
    return results
if __name__=='__main__':collect()
