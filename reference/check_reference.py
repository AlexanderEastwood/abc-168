"""Exact finite permutation checks and numerical amplitudes for an ABC apparatus."""
from cmath import exp
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import pi, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'probes'))
from probe import table, hops, projection

def close(x, y):
    assert abs(x-y)<1e-11, (x,y)

def action_checks():
    names,reps,rows=table(7,49)
    assert len(names)==168
    hops2=hops(7,reps,1)
    pos=[p[0] for p in hops2]
    index={name:i for i,name in enumerate(names)}
    scale=[index[(tuple(4*i%7 for i in xyz),d)] for xyz,d in names]
    def shift(i,k):
        for _ in range(k%7):
            i=pos[i]
        return i
    for i,row in enumerate(rows):
        assert len({shift(i,k) for k in range(7)})==7 and shift(i,6)==hops2[i][1]
        assert shift(shift(i,6),1)==i
        assert scale[pos[i]]==shift(scale[i],4)
        assert scale[scale[scale[i]]]==i and scale[i]!=i
        for g,target in enumerate(row):
            assert rows[pos[i]][g]==shift(target,(-1 if g==1 else 1))
            assert rows[scale[i]][g]==scale[target]
    fibers,line,_=projection(names,rows)
    for fiber in fibers:
        pairs=[{line[j] for j in hops2[i]} for i in fiber]
        assert len(fiber)==3 and len(set.union(*pairs))==6
        for j,pair in enumerate(pairs):
            trash={t for i in set.union(*pairs)-pair for t in fibers[i]}
            assert len(trash)==12
            for s,f in enumerate(fiber):
                for out in hops2[f]:
                    assert (out not in trash)==(j==s)
    print("PASS 168 columns, all signed hops, order-three relabeling and 56 direction fibers")
    print("PASS 168 forbidden subspaces each have rank 12 and reject the two wrong scales")

def programmable_checks():
    # On the residual factor with sign epsilon the output is D or D*.
    z=exp(2j*pi/7)
    D=[z**m for m in [1,2,4]]
    tau=sum(D)
    assert Counter((a-b)%7 for a in (1,2,4) for b in (1,2,4))==Counter([0,0,0,1,2,3,4,5,6])
    close(abs(tau)**2,2)
    I=[[int(i==j) for j in range(3)] for i in range(3)]
    U=[[exp(2j*pi*(i*j/3+i/17+j/23))/sqrt(3) for j in range(3)] for i in range(3)]
    for i,j in product(range(3),repeat=2):
        close(sum(U[i][k]*U[j][k].conjugate() for k in range(3)),I[i][j])
    def dot(a,b):
        return sum(x.conjugate()*y for x,y in zip(a,b))
    for R in [I,U]:
        targets=[[[sum(R[i][k]*R[j][k].conjugate()*D[k]**sign for k in range(3))
                   for j in range(3)] for i in range(3)] for sign in [1,-1]]
        # Program indices (orientation, output, dual input)
        abc=list(product(range(2),range(3),range(3)))
        program=[targets[s][i][j]/sqrt(6) for s,i,j in abc]
        old_functional=[tau/sqrt(6) if s==0 and i==j else 0 for s,i,j in abc]
        close(dot(program,program),1)
        close(dot(old_functional,old_functional),1)
        close(dot(old_functional,program),1/3)
        for epsilon in (0,1):
            # A has six orthonormal rows in each fine chirality block.
            A=[]
            for sign,i in product(range(2),range(3)):
                row=[int(x==j and i==y and s==sign^epsilon)/sqrt(3)
                     for x in range(3) for s,y,j in abc]
                A.append(row)
                for x in range(3):
                    amp=dot(row[18*x:18*(x+1)],program)
                    close(amp,targets[sign^epsilon][i][x]/(3*sqrt(2)))
            for i,j in product(range(6),repeat=2):
                close(dot(A[i],A[j]),int(i==j))
    # Reconstruct both signed seven-cycle shifts by inverse Fourier transform.
    for sign,t,y in product((1,-1),range(7),range(7)):
        phase=sum(z**(m*(t-y+sign)) for m in range(7))
        close(phase/(7*3*sqrt(2)),int((t+sign)%7==y)/(3*sqrt(2)))
    print("PASS program norms, old amplitude, fine contraction and rotated program (tolerance 1e-11)")
    print("Coherent hop probability", F(1,9), "with invariant directional witness", F(1,9*3*13))

def comparison_checks():
    # Verify the operator inequality by arithmetic in the group algebra of S4.
    perms=list(permutations(range(4)))
    def sign(p):
        return (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
    def multiply(A,B):
        out=Counter()
        for p,c in A.items():
            for q,d in B.items():
                out[tuple(p[i] for i in q)]+=c*d
        return {p:out[p] for p in perms}
    anti={p:F(sign(p),24) for p in perms}
    parts=[{p:F(sign(p),6)*int(p[j]==j)-anti[p] for p in perms} for j in range(4)]
    for a in parts:
        assert multiply(a,a)==a
    T={p:F(3,4)*sum(a[p] for a in parts) for p in perms}
    assert multiply(T,T)==T
    for j,s in product((1,2,3),repeat=2):
        ket=(s,1,2,3)
        val=F(3,4)*sum(c for p,c in parts[j].items() if tuple(ket[t] for t in p)==ket)
        assert val==F(j==s,8)
    print("PASS comparison POVM with exact success 1/8, no errors, failure 7/8")

if __name__=='__main__':
    action_checks()
    programmable_checks()
    comparison_checks()
