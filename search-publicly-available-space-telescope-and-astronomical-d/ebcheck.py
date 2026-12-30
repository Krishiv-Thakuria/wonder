"""Check the TESS EB catalog under source and aperture identifiers."""
from common import C,session
import time,re

def check(tic):
    u='https://tessebs.villanova.edu/'+str(tic).zfill(10)
    path=C/f'eb-{tic}.html'
    if not path.exists():
        time.sleep(3)
        r=session.get(u,timeout=(10,30))
        print(r.status_code,u,len(r.content),r.url)
        if r.status_code not in (200,404): r.raise_for_status()
        path.write_bytes(r.content)
    y=re.sub('<(script|style).*?</\\1>', ' ',path.read_text(errors='replace'),flags=re.S)
    print(tic,' '.join(re.sub('<[^>]+>',' ',y).split())[-420:])

if __name__=='__main__':
    for tic in [44691315,22868360,872529354,22868366,48184317]:
        try:check(tic)
        except Exception as e:print(str(e)[:120])
