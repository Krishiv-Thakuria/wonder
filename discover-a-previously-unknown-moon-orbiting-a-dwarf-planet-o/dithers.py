from nt import *
def individual(o):
    a,w,h=loadobs(o)
    if w[0]<1:bb=[(.9,2.4),(.9,1.4),(1.4,1.8),(1.8,2.4)]
    else:bb=[(3.35,4.95),(3.35,3.9),(3.9,4.2),(4.4,4.95)]
    print(o,h['MT_RA'],h['MT_DEC'],h['PC1_1'],h['PC2_2'])
    for lo,hi in bb:
        m=image(a,w,lo,hi)
        v=analyze(m)
        print(lo,hi,' '.join('%.4f'%x for x in v))
if __name__=='__main__':
    for path in sorted(cache.glob('jw0*_*_0000*_nrs1.npz')):
        individual(path.stem)
