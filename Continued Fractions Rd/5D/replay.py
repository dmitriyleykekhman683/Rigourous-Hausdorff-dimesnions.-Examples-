"""Recompute both 5D endpoint certificates from frozen positive witnesses."""
from pathlib import Path
import hashlib,json,platform,sys
import numpy as np
import scipy,numba,flint
from verify_dimension import verify_endpoint
HERE=Path(__file__).resolve().parent
SPECS=[('lower','endpoint_lower_N24_R8_t3700000.npz',3700000,24,8),
       ('upper','endpoint_upper_N20_R14_t3900000.npz',3900000,20,14)]

def validate_witness(kind,name,units,N,R):
 path=HERE/name
 with np.load(path,allow_pickle=False) as s:
  assert str(s['kind'])==kind and int(s['units'])==units
  assert int(s['N'])==N and int(s['R'])==R
 return path

def make_report(results):
 assert set(results)=={'lower','upper'}
 for kind,name,units,N,R in SPECS:
  path=validate_witness(kind,name,units,N,R);r=results[kind]
  assert r['passed'] and r['dimension']==5 and r['kind']==kind and r['tUnits']==units and r['N']==N and r['R']==R
  assert r['witness']==name and r['sha256']==hashlib.sha256(path.read_bytes()).hexdigest()
  if kind=='lower':assert r['ratio_bound']>1 and r['residual_bound']>0
  else:assert r['ratio_bound']<1 and r['residual_bound']<0
 return {'dimension':5,'dimension_interval':['3.7','3.9'],'interval_certified':True,
  'certificates':results,'environment':{'python':sys.version,'platform':platform.platform(),
    'numpy':np.__version__,'scipy':scipy.__version__,'numba':numba.__version__,'python_flint':flint.__version__},
  'assumptions':'The manuscript Section 7 derivative, interpolation and lattice-tail estimates. IEEE-754 binary64 round-to-nearest basic operations; Numba fastmath disabled. Arb at 128 bits encloses scalar powers and constants. All signed digits with |e|<R are retained explicitly; reflection and transverse permutation symmetries reduce only the checked grid rows.'}

def run():
 (HERE/'REPLAY_CERTIFICATE.json').write_text(json.dumps({'interval_certified':False,'status':'verification in progress'},indent=2)+'\n')
 results={}
 for kind,name,units,N,R in SPECS:
  path=validate_witness(kind,name,units,N,R)
  r=verify_endpoint(path);assert r['passed'],kind+' endpoint failed'
  r['sha256']=hashlib.sha256(path.read_bytes()).hexdigest();results[kind]=r
 report=make_report(results)
 (HERE/'REPLAY_CERTIFICATE.json').write_text(json.dumps(report,indent=2)+'\n')
 print('CERTIFIED: 3.7 < dim_H J_E < 3.9.',flush=True)
 return report
if __name__=='__main__':run()
