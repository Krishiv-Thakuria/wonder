"""Download the first tetra recording and five gliding-cell trajectory tables."""
import sys
import external_fetch as zen

FILES={
    'shoal':(17141691,'Experimental_school_Hamilton_recording_A.csv','50a6c4e7ab48d47dba1ab5a1c906816b'),
    'cell_notes':(14751417,'Folder contents.txt','c78afa515b19956835c72fb29843b7cd')
}
for taxon,md5 in [
    ('HA','539a968a0263fe1dc3e7f6fb01034e31'),
    ('NO','9a69b056e669047e78d674cfd665a3a7'),
    ('PL','200efb46719e287667f241d5341bb0fc'),
    ('CC','c5401540c6cbfda5b4609ea8fa262d2d'),
    ('SR','cc6c61815d4e2def7bd6f3e2a2170fe5')
]:
    FILES[taxon]=(14751417,taxon+'-annotated-trajectories.csv',md5)
zen.FILES.update(FILES)

if __name__=='__main__':
    zen.DATA.mkdir(exist_ok=True)
    for key in sys.argv[1:] or FILES:
        zen.download(key)
