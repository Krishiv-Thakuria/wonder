"""Target the additional high-perihelion orbit at the quiet H319125 field."""
from survivor_ps1 import run
from survivors import examine,candidate
from sky import DATA,vec,lonlat
from survivor_refs import score
import numpy as np

if __name__=='__main__':
    import sys
    if '--second' in sys.argv:
        run([('near_pivot',1747828)],limit=14)
        sys.exit(0)
    tag,seed='near_pivot',1933576
    examine(tag,seed)
    f,d,st=candidate(tag,seed)
    # Unexpectedly quiet Subaru position prompted the follow-up. Inspect
    # all other input locations too, using unique keys even within a year.
    for label in np.unique(d['name']):
        a=d[d['name']==label]
        p=lonlat(vec(a['ra'],a['dec']).mean(axis=0))
        try:
            report=score('sky-%.6f-%+.6f'%p,p)
            print('field',label,report,flush=True)
        except Exception as exc:print('failed',label,type(exc).__name__)
    run([(tag,seed)])
