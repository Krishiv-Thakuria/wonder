"""Test the two long-arc recoveries on PS1 detector warps from 2010–14."""
from fink_decams import three_model,ROOT
from fink_tests import images
import time
def run():
    for tag in ['2025_MA352','2025_MG352']:
        p=next(ROOT.glob('cone*/'+tag+'-three.npz')).parent
        folder=p/(tag+'-warps')
        folder.mkdir(exist_ok=True)
        print('object',tag,flush=True)
        try:
            f=three_model(p,tag)
            images(f,folder,64)
        except Exception as e:
            print('unavailable',tag,repr(e)[:140],flush=True)
            time.sleep(10)
if __name__=='__main__':run()
