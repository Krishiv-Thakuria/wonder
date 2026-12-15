"""Search the residual COSMOS edge-pair orbits in pre-DECam Pan-STARRS1 frames."""
from south_chunks import folder,ROOT
from south_audit import passing
from south_stack import run
from pathlib import Path
import time


def cases():
    for p in sorted(folder.glob('*/stats.json')):
        w=p.parent
        for j,s,d in passing(56,w):
            c=w/f'fit{j}'
            if not (w/'looked').exists():continue
            if (c/'fast.csv').exists() or (c/'matches.csv').exists():continue
            yield int(w.name),j,c


if __name__=='__main__':
    for k,j,w in cases():
        if (ROOT/'halt').exists() or (folder/'stop').exists():break
        if (w/'ps1'/'images.csv').exists():continue
        print('remaining',k,j,flush=True)
        try:run(k,j,24)
        except Exception as e:print('unavailable',type(e).__name__,str(e)[:90],flush=True)
        time.sleep(20)
