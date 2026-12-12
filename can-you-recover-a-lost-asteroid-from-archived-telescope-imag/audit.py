"""Cross-check designated observations, alternate names and the MPC isolated tracklet file."""
from train import *
from screen import get
from validate import predictions
import hashlib,gzip,urllib.request,shutil
from collections import Counter

def audit():
    original=historic('2022 OC'); dates=sorted(x['obstime'] for x in original)
    j=json.loads(get('https://ssd-api.jpl.nasa.gov/sbdb.api',{'sstr':'2022 OC','alt-des':'true','full-prec':'true','cov':'mat'},'2022OC.sbdb'))
    report=dict(mpc_count=len(original),mpc_start=dates[0],mpc_end=dates[-1],mpc_I41=sum(x['stn']=='I41' for x in original),jpl_alt=j['object']['des_alt'],jpl_solution=j['orbit']['soln_date'],condition_code=j['orbit']['condition_code'])
    url='https://minorplanetcenter.net/iau/ITF/itf.txt.gz'; path=cache/'itf.txt.gz'
    if not path.exists():
        with urllib.request.urlopen(url,timeout=200) as response,path.open('wb') as f:shutil.copyfileobj(response,f)
    report['itf_sha256']=hashlib.file_digest(path.open('rb'),'sha256').hexdigest()
    frames=loadjson('exposures.json');table=predictions(); training={r['ff']:r for r in csv.DictReader((HERE/'training.csv').open())};coords=[]
    for h in frames:
        key=h['filefracday'];pos=training[key] if h['training'] else table[key];coords.append([float(pos[k]) for k in (('ra','dec') if h['training'] else ('pred_ra','pred_dec'))])
    times=np.array([h['jd'] for h in frames]);coords=np.array(coords);count=Counter();matches=[];daily=Counter()
    # MPC 80-column dates have fractional UTC days. Search within 60 s of mid-exposure.
    with gzip.open(path,'rb') as stream:
        for line in stream:
            count['lines']+=1
            if line[77:80]!=b'I41':continue
            count['I41_lines']+=1
            if line[15:22] not in (b'2022 07',b'2022 08'):continue
            count['I41_Jul_Aug_2022']+=1
            try:
                jd=(2459760.5 if line[20:22]==b'07' else 2459791.5)+float(line[23:32]);dt=(jd-times)*86400
                if np.min(np.abs(dt))>60:continue
                count['I41_near_time']+=1
                a,b,c=map(float,line[32:44].split());d,e,f=map(float,line[45:56].split());ra=(a+b/60+c/3600)*15;dec=(d+e/60+f/3600)*(-1 if line[44:45]==b'-' else 1)
                for i in np.where(abs(dt)<=60)[0]:
                    key=frames[i]['filefracday'];daily[key]+=1;dist=float(np.linalg.norm(offset([ra,dec],coords[i])))
                    if dist<=30:matches.append(dict(ff=key,dt=float(dt[i]),separation=dist,tracklet=line[5:12].decode().strip(),ra=ra,dec=dec))
            except ValueError:count['unparsed']+=1
    report['itf']=count;report['within_60s_by_exposure']=daily;report['within_30arcsec_and_60s']=matches
    print(report);savejson('reporting.json',report)
if __name__=='__main__':audit()
