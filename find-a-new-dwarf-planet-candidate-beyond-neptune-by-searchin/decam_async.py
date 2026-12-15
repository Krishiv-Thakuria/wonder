"""Request color groups through the public SkyMapper asynchronous TAP service."""
import gzip,re
from urllib.parse import urljoin
from decam_color import *
from skymapper import api
endpoint=api.replace('/sync/','/async/')
def adql(r):
    cols='id,ra,dec,mjd,raerr,decerr,ndet,nphot,deltamjd,flags,fwhm,asemi,bsemi,class_star'
    mags=['g','r','i','z','vr']
    good=[f'({b}mag BETWEEN 15.5 AND 24.1 AND {b}err BETWEEN 0.001 AND 0.23)' for b in mags]
    flag=' OR '.join(f'({u} AND ({" OR ".join(good[j+1:])}))' for j,u in enumerate(good[:-1]))
    radius=1.26 if r.total>=300 else 1.92
    return ('SELECT '+cols+','+','.join(b+k for b in mags for k in ['mag','err'])+
            ' FROM ext.nsc_dr2 WHERE '+cone(r.ra,r.dec,radius,'ra','dec')+
            ' AND ndet BETWEEN 2 AND 9 AND deltamjd BETWEEN 0.00051 AND 0.077 AND flags<=3 AND fwhm BETWEEN 0.43 AND 2.7 AND bsemi>0.54*asemi AND ('+flag+')')
def tap(s):
    dest=file(s)
    if dest.exists():return pd.read_csv(dest)
    dest.parent.mkdir(exist_ok=True)
    ticket=work/(dest.name+'.job')
    if ticket.exists():url=ticket.read_text()
    else:
        params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=s,MAXREC='160000',PHASE='RUN')
        reply=requests.post(endpoint,data=params,allow_redirects=False,timeout=(30,120))
        reply.raise_for_status()
        if 'Location' not in reply.headers:raise ValueError(str(reply.status_code)+' '+reply.text[:350])
        url=urljoin(endpoint,reply.headers['Location']).rstrip('/')
        if not url.startswith(endpoint):raise ValueError('unexpected job host')
        ticket.write_text(url)
    assert url.startswith(endpoint) and re.fullmatch('[a-zA-Z0-9_-]+',url[len(endpoint):])
    start=time.monotonic()
    last=''
    while time.monotonic()-start<900:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        r=requests.get(url+'/phase',timeout=(20,60))
        r.raise_for_status()
        state=r.text.strip()
        if state!=last:print('phase',state[:42],flush=True)
        if state=='PENDING' and last!='PENDING':
            r=requests.post(url+'/phase',data={'PHASE':'RUN'},timeout=(30,80),allow_redirects=False)
            r.raise_for_status()
        elif state=='COMPLETED':break
        elif state in ('ERROR','ABORTED'):
            err=requests.get(url+'/error',timeout=50)
            raise ValueError(state+' '+err.text[:810])
        elif state not in ('QUEUED','PENDING','EXECUTING','HELD','RUN'):raise ValueError(state[:140])
        last=state
        time.sleep(13)
    else:raise ValueError('unfinished job')
    with requests.get(url+'/results/result',stream=True,timeout=(25,170)) as r:
        r.raise_for_status()
        data=bytearray()
        for b in r.iter_content(65536):
            data.extend(b)
            if len(data)>44000000:raise ValueError('too large')
    if not data.startswith(b'id,ra,dec') or not data.endswith(b'\n') or data.count(b'\n')-1 in [10000,50000,100000,160000]:raise ValueError(str(data[:140])+' '+str(len(data)))
    tmp=dest.with_suffix('.tmp')
    tmp.write_bytes(gzip.compress(data,compresslevel=4))
    tmp.replace(dest)
    return pd.read_csv(dest)
def run(ids):
    d=plan()
    total=0
    for i in ids:
        if (ROOT/'halt').exists() or (work/'stop').exists() or total>85e6:return
        r=d.loc[i]
        s=adql(r)
        cached=file(s).exists()
        print('field',i,r.ra,r.dec,flush=True)
        a=tap(s)
        if a is None:return
        total+=file(s).stat().st_size
        print(i,len(a),a.mjd.astype(int).nunique(),'total bytes',total,flush=True)
        if not cached and i!=ids[-1]:time.sleep(98)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',nargs='+',type=int)
    run(p.parse_args().ids)
