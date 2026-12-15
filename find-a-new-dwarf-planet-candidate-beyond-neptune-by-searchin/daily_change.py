"""Look for untested measurements entering the MPC archive between snapshots."""
from sky import DATA,dtype,stations
from survey_api import ROOT
from tracks import tracklets,reflex
from known import Catalog
from pathlib import Path
import argparse,hashlib,subprocess,numpy as np,pandas as pd,time

folder=ROOT/'update'


def changed(p):
    w=folder
    w.mkdir(exist_ok=True,parents=True)
    for src,exe in [('parse.cpp','parser'),('daily_change.cpp','compare')]:
        subprocess.run(['c++','-std=c++17','-O3',src,'-o',w/exe],check=True)
    for path in [DATA/'itf.txt.gz',p]:
        with open(path,'rb') as f:print(path.name,hashlib.file_digest(f,'sha256').hexdigest(),flush=True)
    with subprocess.Popen(['gzip','-dc',p],stdout=subprocess.PIPE) as gz:
        with subprocess.Popen([w/'parser'],stdin=gz.stdout,stdout=subprocess.PIPE) as parse:
            gz.stdout.close()
            subprocess.run([w/'compare',DATA/'obs.bin',w/'added.tmp',w/'removed.tmp'],stdin=parse.stdout,check=True)
            if parse.wait() or gz.wait():raise ValueError('truncated input')
    for key in ['added','removed']:(w/(key+'.tmp')).replace(w/(key+'.bin'))


def profile(key):
    a=np.fromfile(folder/(key+'.bin'),dtype=dtype)
    if not len(a):return
    print(key,len(a),'dates',a['mjd'].min(),a['mjd'].max(),flush=True)
    print(pd.Series(a['code'].astype(str)).value_counts().head(6).to_dict(),flush=True)
    d,idx=tracklets(a)
    np.save(folder/(key+'-obs.npy'),idx)
    d=d[d.code.isin([k.decode() for k in stations()])]
    if not len(d):return
    d=reflex(d)
    if not len(d):return
    cat=Catalog(folder) if (folder/'Distant.txt').is_file() else Catalog()
    d['Hproxy']=d.mag-10*np.log10(d.best)
    d[['nearest','sep']]=[cat.near(r.mjd,r.code,r.ra,r.dec,1)[0] for r in d.itertuples()]
    d.to_csv(folder/(key+'-slow.csv'),index=False)
    print('plausible',len(d),'unexplained',sum(d.sep>60),flush=True)
    print(d[d.sep>60].sort_values('signif',ascending=False).head(15)[['name','code','mjd','n','mag','hours','speed','rms','signif','best','Hproxy','sep']].round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wait',type=int,default=0)
    p.add_argument('new',type=Path,nargs='?',default=folder/'itf.txt.gz')
    a=p.parse_args()
    end=time.monotonic()+a.wait*60
    while not a.new.exists() and time.monotonic()<end:
        if (ROOT/'halt').exists():raise SystemExit
        time.sleep(25)
    if not a.new.exists():raise FileNotFoundError('supply second ITF snapshot')
    changed(a.new)
    for key in ['added','removed']:profile(key)
