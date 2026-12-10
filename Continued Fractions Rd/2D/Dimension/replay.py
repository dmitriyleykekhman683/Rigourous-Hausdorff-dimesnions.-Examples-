"""Recompute both endpoint certificates without trusting saved results."""
from pathlib import Path
import hashlib,json
import numpy as np
from verify_dimension import verify_endpoint
HERE=Path(__file__).resolve().parent

def run():
 results={}
 for kind,units in [('lower',1855800),('upper',1855848)]:
  path=HERE/f'endpoint_{kind}_N600_t{units}.npz';s=np.load(path,allow_pickle=False)
  assert (int(s['N']),int(s['R']),int(s['units']),str(s['kind']))==(600,400,units,kind)
  result=verify_endpoint(path);assert result['passed'],kind
  result['sha256']=hashlib.sha256(path.read_bytes()).hexdigest();results[kind]=result
 report={'interval_certified':True,'interval':['1.855800','1.855848'],'N':600,'R':400,'certificates':results}
 (HERE/'REPLAY_CERTIFICATE.json').write_text(json.dumps(report,indent=2));print('CERTIFIED: 1.855800 < dimension < 1.855848.');return report
if __name__=='__main__':run()
