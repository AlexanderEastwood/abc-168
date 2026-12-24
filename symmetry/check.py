"""Test the disturbance of the branch commutant in exact arithmetic."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"probes"))
from probe import table, orbitals, hops
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scale_check import main as verify_hom

def rank(rows):
    basis={}
    for row in rows:
        v=list(map(Fraction,row))
        for j in sorted(basis):
            a=v[j]
            if a:
                v=[b-a*c for b,c in zip(v,basis[j])]
        i=next((i for i,x in enumerate(v) if x),None)
        if i is not None:
            basis[i]=[b/v[i] for b in v]
    return len(basis)

def main():
    verify_hom()
    names, reps, moves=table(7,49)
    n=len(names)
    ids=orbitals(moves,moves)
    d=len(set(ids[0]))
    assert (n,d)==(168,15)
    kernels=[hops(7,reps,c) for c in (1,2,3)]
    avg=[]
    for i in range(n):
        row=[i]+[j for op in kernels for j in op[i]]
        assert len(set(row))==7
        assert sorted(row)==[j for j in range(n) if names[j][0]==names[i][0]]
        avg.append(row)
    # Each kernel is symmetric and equivariant. Test [P, M] = 0 with
    # M[i,j] = t[ids[i][j]]. By transitivity, row zero is sufficient.
    for name,op in zip(['step 1','step 2','step 3','uniform reset'],kernels+[avg]):
        for i,row in enumerate(op):
            assert all(i in op[j] for j in row)
            for j in range(3):
                assert {moves[k][j] for k in row}==set(op[moves[i][j]])
        equations=[]
        for j in range(n):
            left=Counter(ids[k][j] for k in op[0])
            right=Counter(ids[0][k] for k in op[j])
            equations.append([left[a]-right[a] for a in range(d)])
        dim=d-rank(equations)
        assert dim==(15 if op is avg else 9)
        print(name,'joint commutant dimension',dim)
    print('PASS. The uniform reset agrees with averaging all seven signed or idle moves.')

if __name__=='__main__':
    main()
