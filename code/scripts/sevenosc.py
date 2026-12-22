"""Two external oscillator corrections for (5,2) -> (4,3), Sec. S4.3.

Use the independent Hamiltonian construction at first order, and the
normalized displaced line, internal momentum and Gauss constraint at
second order. Keep every color pair and every ordered spatial pair.
These tests do not use a slow-state probability model.
"""
from pathlib import Path
import json
import binaryosc
import mixedosc

if __name__=='__main__':
    out = []
    for n,m in [(5,2),(4,3)]:
        first = binaryosc.check(n,m)
        print(first, flush=True)
        second = mixedosc.check(n,m)
        print(second, flush=True)
        assert second['mixed']==81*(n*n-1)*(m*m-1)
        assert second['inputs']==45*(n*n+m*m-2)
        assert second['axial']==8*(n*n+m*m-2)
        out.append(dict(first=first,second=second))
    target = Path(__file__).resolve().parents[1]/'data'/'sevenosc.json'
    target.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
