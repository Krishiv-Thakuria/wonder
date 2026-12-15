from probe import *
from collections import defaultdict
names='SEDNA 2003VB12 2002MS4 2002AW197 2003AZ84 2005RN43 2005RR43 2004GV9 2002UX25 2007UK126 2002TC302 2003VS2 2004XR190 2010EK139 2013FY27 2012VP113 2014UZ224 2015RR245 1996TL66 2005UQ513 2002KX14 2002TX300 2002XW93 2002XV93 2002VE95 2003MW12 2003OP32 2004NT33 2004TY364 2005QU182 2010RF43 2007JJ43 2004PF115 2005FY9 MAKEMAKE ORCUS QUAOAR HAUMEA ERIS GONGGONG VARUNA IXION 2000WR106 2001KX76 SALACIA VARDА 2007OR10 2002WC19 CHAOS 1998WH24 2001UR163 2002CY224 2004XA192 2004SB60 2003UZ117 2005RM43 2003FY128 2007JH43 2008OG19 2004UX10 2004EW95 2010KZ39 2014WC510 2007XV50 2013FZ27 2013FS28 2003EL61 2003UB313'.replace('А','A').split()
b=mast({'obs_collection':['HST'],'target_name':names+[n[:4]+'-'+n[4:] for n in names if n[0].isdigit()]})
d=json.loads(b)['data'];open('obs.json','wb').write(b)
a=defaultdict(lambda:defaultdict(list))
for r in d:
 if len(r['obs_id'])==9:a[r['target_name']][r['proposal_id']+r['instrument_name'].split('/')[-1]].append(r['t_min'])
for n,v in sorted(a.items()):print(n,*[k+':'+str(len(w))+'/'+str(len(set(int(i) for i in w))) for k,w in v.items()])
