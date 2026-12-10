"""Conservative endpoint/table constants derived from all-node certificates."""
from pathlib import Path
import json,hashlib
import numpy as np
from flint import arb
from verify_dimension import down,up
HERE=Path(__file__).resolve().parent

def run():
 # Run replay.py first to generate the full-action report.
 report=json.loads((HERE/'REPLAY_CERTIFICATE.json').read_text());assert report['interval_certified']
 assert report['interval']==['2.577350','2.578990'] and report['N']==96 and report['R']==50
 lo=report['certificates']['lower'];hi=report['certificates']['upper']
 for kind,units,item in [('lower',2577350,lo),('upper',2578990,hi)]:
  assert item['passed'] and not item['finite_alphabet']
  assert (item['N'],item['R'],item['tUnits'],item['kind'])==(96,50,units,kind)
  name=item['witness'];assert Path(name).name==name
  assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==item['sha256']
 assert lo['ratio_bound']>1 and lo['residual_bound']>0
 assert hi['ratio_bound']<1 and hi['residual_bound']<0
 c=arb('0.00072423');l=arb('0.00043248');u=arb('0.00091934')
 assert c>=arb(lo['C_h_upper']) and c>=arb(hi['C_h_upper'])
 assert l<=arb(lo['tail_coefficient_used']) and u>=arb(hi['tail_coefficient_used'])
 f=(1+arb(lo['C_h_upper']))/(1+c);delta=l-f*arb(lo['tail_coefficient_used'])
 w=np.load(HERE/lo['witness'],allow_pickle=False)['w'];z=arb(float(w[0]))/arb(float(min(w)))
 lower=f*arb(lo['ratio_bound'])+arb(min(0.,down(delta)))*z
 g=(1-arb(hi['C_h_upper']))/(1-c);delta=u-g*arb(hi['tail_coefficient_used'])
 w=np.load(HERE/hi['witness'],allow_pickle=False)['w'];z=arb(float(w[0]))/arb(float(min(w)))
 upper=g*arb(hi['ratio_bound'])+arb(max(0.,up(delta)))*z
 assert lower>1 and upper<1
 result={'passed':True,'h':'1/96','R':50,'C_h':'0.00072423','C_R_u_at_upper':'0.00091934','C_R_l_at_lower':'0.00043248','lower_ratio_bound':down(lower),'upper_ratio_bound':up(upper)}
 (HERE/'TABLE_ROW_CERTIFICATE.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));return result
if __name__=='__main__':run()
