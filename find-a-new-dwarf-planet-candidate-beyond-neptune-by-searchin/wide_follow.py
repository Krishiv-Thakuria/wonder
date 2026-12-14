"""Audit the brightest short-gap hypothesis and the best predicted one."""
from survivor_ps1 import run
from survivors import examine
if __name__=='__main__':
    tests=[('wide',160786),('wide',102448)]
    for tag,k in tests:examine(tag,k)
    run(tests)
