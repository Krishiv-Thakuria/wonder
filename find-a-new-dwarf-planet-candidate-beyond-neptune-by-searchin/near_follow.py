"""Additional preselected PS1 image checks of two three-short-visit orbits."""
from survivor_ps1 import run
from survivors import examine
if __name__=='__main__':
    # The largest perihelion and the lowest prediction error among
    # prograde solutions with perihelion beyond Neptune.
    tests=[('near_brief',304357),('near_brief',64632)]
    import sys
    if '--retro' in sys.argv:
        tests=[('near_brief',257140),('near_brief',290428)]
    for tag,k in tests:examine(tag,k)
    if '--decam' in sys.argv:
        from sweep import select,test
        for k in (257140,290428):
            key='near_brief_'+str(k)
            select(key)
            test(key,maximum=12)
        sys.exit(0)
    run(tests)
