"""Rebuild the infrared study and report figures from the working directory."""
import subprocess
import sys

STEPS='select fields isolate stamps context position names epochs control photometry tess curves recurrence gaia summary plot'.split()


if __name__=='__main__':
    for step in STEPS:
        print('Running',step,flush=True)
        subprocess.run([sys.executable,'heat_'+step+'.py'],check=True)
