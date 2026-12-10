"""Outward rounded table constants, rigorously derived from all-row tests."""
from pathlib import Path
import json
import numpy as np
from flint import arb
from verify_dimension import down,up
HERE=Path(__file__).resolve().parent

def run(report=None):
 if report is None:report=json.loads((HERE/'REPLAY_CERTIFICATE.json').read_text())
 lo=report['certificates']['lower'];hi=report['certificates']['upper']
 c=arb('0.02513894');l=arb('0.00113352');u=arb('0.02212552')
 assert c>=arb(lo['C_h_upper']) and c>=arb(hi['C_h_upper'])
 assert l<=arb(lo['tail_coefficient_used']) and u>=arb(hi['tail_coefficient_used'])
 # A_new=f*A_old+(l-f*l_old)*1*b0'. The correction is nonnegative.
 f=(1+arb(lo['C_h_upper']))/(1+c)
 assert l-f*arb(lo['tail_coefficient_used'])>=0
 lower=f*arb(lo['ratio_bound'])
 # B_new=g*B_old+(u-g*u_old)*1*b0'. Bound a positive correction.
 g=(1-arb(hi['C_h_upper']))/(1-c)
 delta=u-g*arb(hi['tail_coefficient_used'])
 w=np.load(HERE/hi['witness'],allow_pickle=False)['w'];origin=arb(float(w[0]));minimum=arb(float(min(w)))
 if delta<=0:correction=arb(0)
 else:
  assert delta>=0
  correction=delta*origin/minimum
 upper=g*arb(hi['ratio_bound'])+correction
 assert lower>1 and upper<1
 result={'C_h':'0.02513894','C_R_u_at_upper':'0.02212552','C_R_l_at_lower':'0.00113352','lower_ratio_bound':down(lower),'upper_ratio_bound':up(upper),'passed':True}
 (HERE/'TABLE_ROW_CERTIFICATE.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));return result
if __name__=='__main__':run()
