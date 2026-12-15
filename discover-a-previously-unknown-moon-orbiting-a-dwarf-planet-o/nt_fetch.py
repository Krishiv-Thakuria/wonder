from prism import *
if __name__=='__main__':
    download(('2004NT33','jw02418-o124_t042_nirspec_prism-clear'))
    for j in range(1,5):
        download(('2004NT33',f'jw02418124001_02101_0000{j}_nrs1'))
