"""Public Gemini North NIRI archive images of 2004 NT33."""
from fetch import *
import hashlib,re
def niri():
    p=cache/'niri.json'
    if not p.exists():
        p.write_bytes(subprocess.check_output(['curl','-fsSL','https://archive.gemini.edu/jsonsummary/object=2004%20NT33']))
    return [v for v in json.loads(p.read_bytes()) if v['program_id'] in ('GN-2009A-Q-6','GN-2009B-Q-30','GN-2011B-Q-47') and v['instrument']=='NIRI' and v['object']=='2004 NT33']
if __name__=='__main__':
    for v in sorted(niri(),key=lambda r:(r['filter_name']!='J',r['ut_datetime'])):
        name=v['filename']
        assert re.fullmatch('N[0-9]+S[0-9]+[.]fits[.]bz2',name)
        path=cache/name
        if path.exists():continue
        try:
            raw=subprocess.check_output(['curl','-fsSL','--max-time','180','https://archive.gemini.edu/file/'+name])
            assert hashlib.md5(raw).hexdigest()==v['file_md5']
            path.write_bytes(raw)
            print(name,flush=True)
        except Exception as e:print('ERROR',name,e,flush=True)
        time.sleep(2)
