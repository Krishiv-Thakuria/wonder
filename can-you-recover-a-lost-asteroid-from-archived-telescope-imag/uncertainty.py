from screen import *
from train import savejson

def uncertainty():
    p=dict(COMMAND='DES=2022 OC;',CENTER='I41',EPHEM_TYPE='OBSERVER',START_TIME='2026-12-12',STOP_TIME='2026-12-13',STEP_SIZE='1 d',QUANTITIES='1,9,36,37',CSV_FORMAT='YES',ANG_FORMAT='DEG')
    j=json.loads(get('https://ssd.jpl.nasa.gov/api/horizons.api',dict(format='json',**{k:"'"+v+"'" for k,v in p.items()}),'2022OC-late.json'))
    print(j['result'].split('$$SOE')[0][-330:]);print(j['result'].split('$$SOE')[1].split('$$EOE')[0])
if __name__=='__main__':uncertainty()
