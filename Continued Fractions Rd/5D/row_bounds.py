"""Certify the outward-rounded constants displayed in the 5D endpoint table."""
from pathlib import Path
import hashlib,json
import numpy as np
from flint import arb
from verify_dimension import down,up
from replay import SPECS,make_report
HERE=Path(__file__).resolve().parent

def run(report=None):
 if report is None:report=json.loads((HERE/'REPLAY_CERTIFICATE.json').read_text())
 make_report(report['certificates'])
 lo=report['certificates']['lower'];hi=report['certificates']['upper']
 cl=arb('0.07152883');cu=arb('0.14725417');lower_tail=arb(0);upper_tail=arb('0.04073156')
 assert cl>=arb(lo['C_h_upper']) and cu>=arb(hi['C_h_upper'])
 assert lo['tail_coefficient_used']==0 and upper_tail>=arb(hi['tail_coefficient_used'])
 lower=(1+arb(lo['C_h_upper']))/(1+cl)*arb(lo['ratio_bound'])
 factor=(1-arb(hi['C_h_upper']))/(1-cu)
 delta=upper_tail-factor*arb(hi['tail_coefficient_used'])
 with np.load(HERE/hi['witness'],allow_pickle=False) as s:w=s['w']
 if delta<=0:correction=arb(0)
 else:
  assert delta>=0;correction=delta*arb(float(w[0]))/arb(float(min(w)))
 upper=factor*arb(hi['ratio_bound'])+correction
 assert lower>1 and upper<1
 result={'passed':True,'dimension':5,'dimension_interval':['3.7','3.9'],
  'lower':{'t':'3.7','h':'1/24','R':8,'C_h':'0.07152883','tail_coefficient':'0','ratio_bound':down(lower)},
  'upper':{'t':'3.9','h':'1/20','R':14,'C_h':'0.14725417','tail_coefficient':'0.04073156','ratio_bound':up(upper)}}
 (HERE/'TABLE_ROW_CERTIFICATE.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(result,indent=2),flush=True);return result
if __name__=='__main__':run()
