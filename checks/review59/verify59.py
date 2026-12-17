"""Run the independent finite checks for Draft 59. Pass --brute for distances."""
import argparse, subprocess, sys
from pathlib import Path

def main():
    if sys.version_info < (3,10) or not __debug__ or sys.flags.optimize:
        raise SystemExit("Use unoptimized Python 3.10 or newer.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--brute',action='store_true',help='also check distances on all 4-subsets')
    opts=parser.parse_args()
    base=Path(__file__).resolve().parent
    for key in ('templates','colours','real','exchange','bounds','witness'):
        name=key+'59.py'
        print('Running',name,flush=True)
        cmd=[sys.executable,'-E','-B',str(base/name)]
        if key=='witness' and opts.brute:
            cmd.append('--brute')
        subprocess.run(cmd,cwd=base,check=True)
    print('PASS. Finite computations only. The inductive proof requires mathematical review.')
if __name__=='__main__':
    main()
