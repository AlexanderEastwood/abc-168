"""Exact Mackey-kernel check. No external packages. Python 3.9+.
Compute Hom dimensions by listing all pair-stabilizer eigenvalues modulo 49.
"""
from collections import Counter


def table(p, e):
    q = p**e
    dimension = p**(e-1)*(p-1)//2
    units = [a for a in range(1,q) if a%p]
    gen = next(g for g in units if len({pow(g,j,q) for j in range(len(units))})==len(units))
    # Character j sends g^k to exp(2pi i jk / dimension), hence kills -1.
    log = {pow(gen,k,q): k%dimension for k in range(len(units))}
    equal = {(log[a],log[a]) for a in units}
    transverse = {(log[a],log[pow(a,-1,q)]) for a in units}
    spectra = [equal, transverse]
    if e == 2:
        nearby = set()
        for a in units:
            for sign in (1,-1):
                d = (sign*pow(a,-1,q))%q
                for b in range(q):
                    k = (a+p*b)%q
                    if (d*p-k*p)%q == 0:
                        nearby.add((log[a],log[k]))
        spectra.append(nearby)
    # Explicitly check transitivity on neighboring slopes p times a nonzero unit.
    assert {s*x*x%p for x in range(1,p) for s in (1,-1)} == set(range(1,p))
    chars = range(dimension)
    H = [[sum(all((i*a-j*b)%dimension==0 for a,b in sp) for sp in spectra)
           for j in chars] for i in chars]
    for i in chars:
        for j in chars:
            tame = e==2 and i%p==j%p==0
            assert H[i][j] == (i==j)+((i+j)%dimension==0)+int(tame)
    return H


def main():
    p=7
    old = table(p,1)
    full = table(p,2)
    mixed = [row[::p] for row in full[::p]]
    assert old == [[2,0,0],[0,1,1],[0,1,1]]
    assert all(mixed[i][j]-old[i][j]==1 for i in range(3) for j in range(3))
    for name,H,rank,split in [('mod 7',old,6,4), ('mixed',mixed,15,7), ('mod 49',full,51,25)]:
        d = sum(map(sum,H))
        diagonal = sum(row[i] for i,row in enumerate(H))
        assert (d,diagonal)==(rank,split)
        print(name, 'commutant dimension',d, 'after retaining all scale actions', diagonal)
    print('mod 7 character Hom matrix',old)
    print('mixed character Hom matrix',mixed)
    print('full row sums',sorted(Counter(map(sum,full)).items()))


if __name__ == '__main__':
    main()
