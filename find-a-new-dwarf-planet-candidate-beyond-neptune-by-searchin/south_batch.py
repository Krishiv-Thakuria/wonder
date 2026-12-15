"""Check dense-field hits with fast motion, the unlinked archive and SkyBoT."""
import argparse,json,time
from south_audit import test,dest,ROOT,passing
from south_chunks import folder


def run(minutes,remote):
    end=time.monotonic()+minutes*60
    while True:
        for p in sorted(folder.glob('*/stats.json')):
            if (ROOT/'halt').exists() or (dest/'stop').exists():return
            w=p.parent
            marker=w/('looked' if remote else 'checked')
            if marker.exists():continue
            if json.loads(p.read_text())['passes']:
                print('block',w.name,flush=True)
                test(56,remote,w)
                if remote:time.sleep(15)
            marker.touch()
        if time.monotonic()>end:return
        time.sleep(50)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    p.add_argument('--remote',action='store_true')
    a=p.parse_args()
    run(a.minutes,a.remote)
