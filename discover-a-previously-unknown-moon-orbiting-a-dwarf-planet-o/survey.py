from probe import mast
from fetch import *
def survey():
    path=cache/'18010.json'
    if not path.exists():
        path.write_bytes(mast({'obs_collection':['HST'],'proposal_id':['18010']}))
    return sorted(json.loads(path.read_bytes())['data'],key=lambda r:r['t_min'])
if __name__=='__main__':
    for r in survey():
        if len(r['obs_id'])==9 and r['t_exptime']>0:get(r)
