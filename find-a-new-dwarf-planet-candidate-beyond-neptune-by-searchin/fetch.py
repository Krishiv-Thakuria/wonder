"""Fetch public inputs once. Retain hashes: the MPC endpoints change regularly."""
import argparse, hashlib, json, pathlib, subprocess

base = "https://www.minorplanetcenter.net/iau/"
sources = {"itf.txt.gz":base+"ITF/itf.txt.gz", "Distant.txt":base+"MPCORB/Distant.txt",
           "ObsCodes.html":base+"lists/ObsCodes.html",
           "de440s.bsp":"https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp"}

def prepare(folder):
    folder.mkdir(exist_ok=True,parents=True)
    hashes={}
    for name,url in sources.items():
        path=folder/name
        if not path.exists():
            temp=path.with_suffix(".part")
            subprocess.run(["curl","-fLSs","--retry","2","--max-time","1800",url,"-o",str(temp)], check=True)
            temp.replace(path)
        with path.open("rb") as f:
            hashes[name]=hashlib.file_digest(f,"sha256").hexdigest()
        print(name,hashes[name],flush=True)
    (folder/"hashes.json").write_text(json.dumps(hashes,indent=2)+"\n")
    exe=(folder/"parse").resolve()
    subprocess.run(["c++","-std=c++17","-O3","parse.cpp","-o",str(exe)],check=True)
    with (folder/"obs.part").open("wb") as dest:
        with subprocess.Popen(["gzip","-dc",str(folder/"itf.txt.gz")],stdout=subprocess.PIPE) as gz:
            subprocess.run([str(exe)],stdin=gz.stdout,stdout=dest,check=True)
            if gz.wait(): raise ValueError("bad gzip input")
    (folder/"obs.part").replace(folder/"obs.bin")

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=pathlib.Path,nargs="?",default=pathlib.Path("data"))
    prepare(parser.parse_args().folder)
