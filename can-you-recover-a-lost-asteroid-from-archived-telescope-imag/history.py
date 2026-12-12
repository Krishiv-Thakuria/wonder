from screen import *
import time,sys,collections

def historic(name):
    f=cache/(name.replace(' ','')+'.ades')
    if not f.exists():
        req=urllib.request.Request('https://data.minorplanetcenter.net/api/get-obs',headers={'Content-Type':'application/json'},data=json.dumps({'desigs':[name],'output_format':['ADES_DF']}).encode(),method='GET')
        with urllib.request.urlopen(req,timeout=45) as r:
            b=r.read()
        json.loads(b)[0]['ADES_DF']
        f.write_bytes(b)
    return json.loads(f.read_bytes())[0]['ADES_DF']
if __name__=='__main__':
    q=rank(screen());
    for s in q[:12]:
        try:
            rows=historic(s['pdes']); dates=sorted(x['obstime'] for x in rows); print(s['pdes'],len(rows),dates[0],dates[-1],collections.Counter(x['stn'] for x in rows),flush=True)
        except Exception as e:print(e)
        time.sleep(1)
