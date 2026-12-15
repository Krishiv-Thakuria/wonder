from prism import *
if __name__=='__main__':
    for o in ['jw04627-o002_t001_nirspec_g395m-f290lp']+[f'jw04627002001_02101_0000{j}_nrs1' for j in range(1,5)]:
        download(('2004NT33',o))
