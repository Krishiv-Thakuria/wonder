"""Check trial files, then tabulate conditional recovery fractions."""
import sys
from collections import Counter
if __name__=='__main__':
    a=Counter();b=Counter()
    for line in open(sys.argv[1]):
        if not line.startswith('trial '):continue
        v=line.split()
        if len(v)==10:
            key=(float(v[2]),float(v[3]))
            success=float(v[5])>65 and float(v[9])<=.75
        else:
            assert len(v)==8
            key=(float(v[2]),)
            success=float(v[-1])>2.3865 and float(v[-2])<=1.5
        a[key]+=1
        b[key]+=int(success)
    assert sum(a.values()) in (1920,10240)
    for k in sorted(a):print(*k,b[k],a[k])
