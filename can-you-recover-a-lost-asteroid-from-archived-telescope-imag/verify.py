"""Check the committed evidence, without network, credentials or installed packages."""
from pathlib import Path
import csv,json,hashlib,statistics,math
folder=Path('evidence')
def read(f):
    with (folder/f).open() as stream:return list(csv.DictReader(stream))
def load(f):return json.loads((folder/f).read_text())
def distance(r,x,y):return 3600*math.hypot((float(r['ra'])-x)*math.cos(math.radians(y)),float(r['dec'])-y)
def check():
    f={h['filefracday']:h for h in load('exposures.json')};train=read('training.csv');table={r['ff']:r for r in read('predictions.csv')}
    assert len(f)==26 and len(train)==11 and len(table)==15
    assert {h['ff'] for h in train}=={i for i in f if f[i]['training']}
    assert set(table)=={i for i in f if not f[i]['training']}
    assert len(set(load('baseline.json')['obsids']))==34
    assert hashlib.sha256((folder/'predictions.csv').read_bytes()).hexdigest()=='7fd5633454fc7e41ee4b88d68d932421ac0679ad026e0a73f1a84e4f91f1988f'
    print('Frozen prediction hash and disjoint training and validation sets verified')
    if not (folder/'measured.csv').exists():return
    ledger={r['ff']:r for r in read('coverage.csv')};assert set(ledger)==set(table)
    for template,field in [('ZTF','ztf_test'),('PS1','ps1_test')]:
        rows=[r for r in read('measured.csv') if r['template']==template];assert len(set(r['ff'] for r in rows))==len(rows)
        assert set(r['ff'] for r in rows)=={k for k in table if ledger[k][field]!='unavailable'}
        hits=[r for r in rows if r['status']=='hit'];print(template,len(hits),'hits in',len(rows),'tested of',len(table))
        for r in hits:
            h=f[r['ff']];p=table[r['ff']];assert r['status']==ledger[r['ff']][field]
            assert abs(distance(r,float(p['pred_ra']),float(p['pred_dec']))-float(r['err']))<1e-6
            assert abs(distance(r,h['ra'],h['dec'])-float(r['old_err']))<1e-6
            assert float(r['sn'])>=5 and float(r['err'])<=max(1.5,3*math.hypot(float(p['sd_major']),.25))
        if not hits:continue
        for k in ['err','old_err']:
            x=[float(r[k]) for r in hits];print(k, 'median %.3f rms %.3f max %.3f'%(statistics.median(x),math.sqrt(statistics.mean(v*v for v in x)),max(x)))
    for k,v in load('controls.json').items():
        assert sum(v['histogram'])==v['usable'] and sum(v['histogram'][v['observed']:])==v['at_least_observed']
        print(k,v['at_least_observed'],'of',v['usable'],'common translations reached the observed count')
if __name__=='__main__':check()
