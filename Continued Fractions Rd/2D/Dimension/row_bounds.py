"""Verify the printed table coefficients using the report from replay.py."""
from pathlib import Path
import json,hashlib
import numpy as np
from flint import arb
from verify_dimension import down,up
HERE=Path(__file__).resolve().parent

def run():
 # Run replay.py first to generate this full-action certificate.
 report=json.loads((HERE/'REPLAY_CERTIFICATE.json').read_text());assert report['interval_certified']
 assert report['interval']==['1.855800','1.855848'] and report['N']==600 and report['R']==400
 lo=report['certificates']['lower'];hi=report['certificates']['upper']
 for kind,units,item in [('lower',1855800,lo),('upper',1855848,hi)]:
  assert item['passed'] and (item['N'],item['R'],item['tUnits'],item['kind'])==(600,400,units,kind)
  name=item['witness'];assert Path(name).name==name
  assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==item['sha256']
 assert lo['ratio_bound']>1 and lo['residual_bound']>0
 assert hi['ratio_bound']<1 and hi['residual_bound']<0
 c=arb('0.0000076651');l=arb('0.000062613');u=arb('0.000066493')
 assert c>=arb(lo['C_h_upper']) and c>=arb(hi['C_h_upper'])
 assert l<=arb(lo['C_R_lower']) and u>=arb(hi['C_R_upper'])
 f=(1+arb(lo['C_h_upper']))/(1+c);delta=l-f*arb(lo['C_R_lower'])
 w=np.load(HERE/lo['witness'],allow_pickle=False)['w'];z=arb(float(w[0]))/arb(float(min(w)))
 lower=f*arb(lo['ratio_bound'])+arb(min(0.,down(delta)))*z
 g=(1-arb(hi['C_h_upper']))/(1-c);delta=u-g*arb(hi['C_R_upper'])
 w=np.load(HERE/hi['witness'],allow_pickle=False)['w'];z=arb(float(w[0]))/arb(float(min(w)))
 upper=g*arb(hi['ratio_bound'])+arb(max(0.,up(delta)))*z
 assert lower>1 and upper<1
 result={'passed':True,'h':'1/600','R':400,'C_h':'0.0000076651','C_R_u_at_upper':'0.000066493','C_R_l_at_lower':'0.000062613','lower_ratio_bound':down(lower),'upper_ratio_bound':up(upper)}
 (HERE/'TABLE_ROW_CERTIFICATE.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));return result
if __name__=='__main__':run()
