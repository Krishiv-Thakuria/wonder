"""Summarize the top 12 candidates after search.py and history.py."""
from train import writecsv
from history import historic
from pixels import frames
from screen import rank,screen
rows=[]
for s in rank(screen())[:12]:
    name=s['pdes']; his=historic(name)
    rows.append({k:s[k] for k in ['pdes','first_obs','last_obs','condition_code','V','delta']}|dict(mpc=len(his),mpc_I41=sum(x['stn']=='I41' for x in his),before=len(frames(name,'first')),after=len(frames(name))))
writecsv('screening.csv',rows)
print(sum(x['before']+x['after'] for x in rows),'candidate exposures')
