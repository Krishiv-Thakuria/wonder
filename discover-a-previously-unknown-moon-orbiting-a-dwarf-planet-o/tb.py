from probe import mast
from fetch import *
def obs():
    p=cache/'tb.json'
    if not p.exists():p.write_bytes(mast({'obs_collection':['HST'],'target_name':['2005TB190']}))
    return sorted(json.loads(p.read_bytes())['data'],key=lambda r:r['t_min'])
if __name__=='__main__':
    for r in obs():get(r)
