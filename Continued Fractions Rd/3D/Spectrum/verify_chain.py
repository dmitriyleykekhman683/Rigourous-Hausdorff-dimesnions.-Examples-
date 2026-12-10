"""Replay the saved spectrum proof without trusting any reported pass flags.
Usage: python verify_chain.py
"""
from pathlib import Path
import json,hashlib,platform,sys
import numpy as np
import scipy,numba,flint
from verified_spectrum import verify_endpoint,Q
from spectrum_tail import certify_tail,certify_terminal
HERE=Path(__file__).resolve().parent

def check_witness(row,entry,kind,units):
    name=entry['witness'];assert Path(name).name==name
    path=HERE/name;s=np.load(path,allow_pickle=False)
    assert str(s['kind'])==kind and int(s['units'])==units
    assert set(map(tuple,s['D']))==set(map(tuple,row['D']))
    assert str(s['mode'])==('prefix' if kind=='upper' else 'cofinite')
    if kind=='upper':assert int(s['cutoff'])==row['Qcut']
    result=verify_endpoint(path);assert result['passed']
    result['sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    return result

def run():
    report=json.loads((HERE/'CERTIFICATE.json').read_text());rows=report['steps']
    assert rows
    terminal=certify_terminal(128);previous=3000000;verified=[]
    for j,row in enumerate(rows,1):
        a=row['t1Units'];b=row['t2Units'];q=row['Qcut'];D=row['D']
        assert isinstance(a,int) and isinstance(b,int) and 0<a<b==previous
        assert len(set(map(tuple,D)))==len(D) and all(Q(e)<=q for e in D)
        tail=certify_tail(b,q,128)
        assert row['k0']==tail['original_prefix_count']-len(D) and row['k0']>=1
        upper=check_witness(row,row['prefixUpper'],'upper',a)
        lower=None
        if j==1:assert b==3000000 and not D
        else:lower=check_witness(row,row['bridgeLower'],'lower',b)
        verified.append({'step':j,'t1Units':a,'t2Units':b,'Qcut':q,'k0':row['k0'],'D':D,'tail':tail,'prefixUpper':upper,'bridgeLower':lower})
        previous=a;print('REPLAY LINK CERTIFIED',j,flush=True)
    assert previous<=terminal['upperUnits']
    env={'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'scipy':scipy.__version__,'numba':numba.__version__,'python_flint':flint.__version__}
    result={'certifiedFullSpectrum':True,'terminal':terminal,'steps':verified,'environment':env,'assumptions':'The spectrum lemma and K=4 and the Section 7 interpolation/eigenfunction-tail bounds in the manuscript. Basic binary64 operations obey IEEE-754 rounding to nearest; nextafter gives adjacent binary64 numbers; Numba fastmath is disabled.'}
    (HERE/'REPLAY_CERTIFICATE.json').write_text(json.dumps(result,indent=2))
    print('INDEPENDENT REPLAY: FULL DIMENSION SPECTRUM CERTIFIED.',flush=True)
    return result
if __name__=='__main__':run()
