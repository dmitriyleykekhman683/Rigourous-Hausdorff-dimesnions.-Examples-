"""Reproduce the decimal bracket using independent C++ ball verification."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction
import argparse
import os
import re
import shlex
import struct
import subprocess
import sys

BASE=Path(__file__).resolve().parent
TRIALS=(('lower','1.007344493'),('upper','1.007344494'))

def compile_verifier(destination):
    compiler=shlex.split(os.environ.get('CXX','g++'))
    command=compiler+['-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                      str(BASE/'verify.cc'),'-o',str(destination)]
    if 'MPFR_LIBS' in os.environ:
        options=[shlex.split(os.environ['MPFR_LIBS'])]
    elif sys.platform.startswith('linux'):
        options=[['-l:libmpfr.so.6'],['-lmpfr']]
    else:options=[['-lmpfr']]
    for flags in options:
        result=subprocess.run(command+flags,capture_output=True,text=True)
        if result.returncode==0:return
    raise RuntimeError(result.stderr)

def check_report(line,label,decimal_trial):
    pattern=(r's (\S+) centers (\d+) residual \[([^,]+), ([^\]]+)\] '
             r'H \[([^,]+), ([^\]]+)\] max Q (\S+) max tail (\S+) '
             r'max u (\S+) K (\d+) L (\d+) s_interval \[([^,]+), ([^\]]+)\]')
    match=re.fullmatch(pattern,line.strip())
    if not match:raise RuntimeError('Unrecognized verifier report')
    s,count,lo,hi,hlo,hhi,q,tail,u,K,L,slo,shi=match.groups()
    if float(s)!=float(decimal_trial) or (int(count),int(K),int(L))!=(60,20,44):
        raise RuntimeError('Unexpected trial or polynomial orders')
    f=lambda v:Fraction(float(v))
    # The printed exponent bounds are binary64 interval endpoints. Using
    # Fraction checks containment of the exact decimal target, not just
    # containment of its floating-point approximation.
    if not f(slo)<=Fraction(decimal_trial)<=f(shi):
        raise RuntimeError('Exact decimal trial is not enclosed')
    if not (f(hlo)>=Fraction('0.4459') and f(hhi)<=Fraction('1.5297')):
        raise RuntimeError('Requested uniform H bounds did not pass')
    if not (f(q)<Fraction('0.844038') and f(tail)<Fraction('3e-22')):
        raise RuntimeError('Requested composition or tail bound did not pass')
    if label=='lower':
        good=f(lo)>=Fraction('1e-10') and f(hi)<=Fraction('6.6e-10')
    else:
        good=f(lo)>=Fraction('-5.5e-10') and f(hi)<=Fraction('-6.7e-11')
    if not good:raise RuntimeError('The required residual enclosure did not pass')

def negative_checks(binary,certificate,temp):
    source=certificate.read_bytes()
    count,K=struct.unpack_from('<ii',source)
    radii_offset=16+16*count
    coefficients_offset=radii_offset+8*count+8*count
    cases=[]
    changed=bytearray(source)
    struct.pack_into('<d',changed,radii_offset,0.75)
    cases.append(('invalid_radius',changed))
    changed=bytearray(source)
    struct.pack_into('<d',changed,coefficients_offset+8,0.125)
    cases.append(('nonhermitian',changed))
    changed=bytearray(source)
    struct.pack_into('<d',changed,coefficients_offset,-1.0)
    cases.append(('nonpositive',changed))
    cases.append(('truncated',source[:-32]))
    for name,payload in cases:
        path=temp/(name+'.bin')
        path.write_bytes(payload)
        r=subprocess.run([str(binary),str(path)],capture_output=True,text=True)
        if r.returncode==0:raise RuntimeError('Invalid certificate accepted: '+name)
    print('Negative checks passed: invalid radius, non-Hermitian coefficients, '
          'nonpositive test, and truncated file.',flush=True)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--verify-stored',action='store_true',
                        help='verify the supplied certificates without NumPy generation')
    args=parser.parse_args()
    if sys.byteorder!='little':raise RuntimeError('Certificate files require a little-endian host')
    with TemporaryDirectory(prefix='eighth-dimension-') as directory:
        temp=Path(directory)
        binary=temp/'verify'
        compile_verifier(binary)
        for label,trial in TRIALS:
            if args.verify_stored:path=BASE/(label+'.bin')
            else:
                path=temp/(label+'.bin')
                subprocess.run([sys.executable,str(BASE/'generate.py'),'--s',trial,
                                '--degree','20','--output',str(path)],check=True)
            r=subprocess.run([str(binary),str(path)],capture_output=True,text=True,check=True)
            print(r.stdout,end='',flush=True)
            check_report(r.stdout,label,trial)
            if label=='lower':lower_certificate=path
        negative_checks(binary,lower_certificate,temp)
    print('CERTIFIED: 1.007344493 < dim_H J(z^2+1/8) < 1.007344494',flush=True)

if __name__=='__main__':main()
