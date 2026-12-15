import json,subprocess
def mast(filters):
 req={'service':'Mast.Caom.Filtered','params':{'columns':'obs_id,target_name,proposal_id,instrument_name,t_min,filters,t_exptime','filters':[{'paramName':k,'values':v} for k,v in filters.items()]},'format':'json','pagesize':10000,'page':1}
 return subprocess.check_output(['curl','-sS','--max-time','90','https://mast.stsci.edu/api/v0/invoke','--data-urlencode','request='+json.dumps(req)])
