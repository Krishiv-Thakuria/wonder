"""Download and check a complete public InstCal image, resuming when supported."""
from pathlib import Path
import requests,hashlib,re,time
from contextlib import contextmanager
from types import SimpleNamespace
from survey_api import ROOT

class Mosaic:
    def __init__(self,folder,md5):
        assert re.fullmatch('[0-9a-f]{32}',md5)
        self.folder=Path(folder)
        self.md5=md5
        self.path=self.folder/(md5+'.mosaic.part')
        self.url='https://astroarchive.noirlab.edu/api/retrieve/'+md5
    def check(self):
        if (ROOT/'halt').exists() or (self.folder/'stop').exists():raise SystemExit
    def download(self):
        self.check()
        size=self.path.stat().st_size if self.path.exists() else 0
        if size:
            with self.path.open('rb') as inp:
                if hashlib.file_digest(inp,'md5').hexdigest()==self.md5:return
        h={'Accept-Encoding':'identity'}
        if size:h['Range']=f'bytes={size}-'
        with requests.get(self.url,stream=True,headers=h,timeout=(40,360)) as r:
            r.raise_for_status()
            n=int(r.headers['Content-Length'])
            if r.status_code==206:
                assert r.headers['Content-Range']==f'bytes {size}-{size+n-1}/{size+n}'
            else:
                assert r.status_code==200
                size=0
            assert 0<n and n+size<395000000
            print('receiving',self.md5,n,'starting at',size,flush=True)
            with self.path.open('ab' if size else 'wb') as f:
                for chunk in r.iter_content(262144):
                    self.check()
                    f.write(chunk)
                    if f.tell()%20971520<len(chunk):print('bytes',f.tell(),time.ctime(),flush=True)
                assert f.tell()==size+n
        with self.path.open('rb') as inp:
            actual=hashlib.file_digest(inp,'md5').hexdigest()
        if actual!=self.md5:raise ValueError('archive MD5 mismatch')
        print('verified archive',self.md5,time.ctime(),flush=True)
    @contextmanager
    def open(self,url,**kwargs):
        assert url==self.url
        with self.path.open('rb') as f:
            yield SimpleNamespace(raw=f,headers={'Content-Length':str(self.path.stat().st_size)},raise_for_status=lambda:None)
    def complete(self):
        self.path.unlink()
