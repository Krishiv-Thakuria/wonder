from archive import *
import sys
q=rank(screen())
for i in list(map(int,sys.argv[1:])) or range(12):
    s=q[i]
    for side in ['last','first']:
        try:
            hits=coverage(s,side)
            print(i,s['pdes'],side,len(hits),flush=True)
            for h in hits:print(h['obsdate'][:16],h['filtercode'],round(h['V'],2),h['maglimit'][:5],round(h['a3'],2),round(h['b3'],2),h['seeing'][:4],flush=True)
            (cache/(s['pdes'].replace(' ','')+'-'+side+'.hits')).write_text(json.dumps(hits,indent=1))
        except Exception as e: print(s['pdes'],side,repr(e),flush=True)
        time.sleep(1)
