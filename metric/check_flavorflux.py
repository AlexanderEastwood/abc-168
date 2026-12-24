"""Exact checks for flavorflux.md. Standard library, integer and rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import factorial

def pauli(n):
    # Coordinates: spin, flavor, real/imaginary.
    def column(a, i):
        s, k = divmod(i, 2*n)
        if a == 0:
            return 1, i
        if a == 1:
            return 1, (1-s)*2*n+k
        if a == 2:
            return (-1)**(s+k), (1-s)*2*n+(k ^ 1)
        return (-1)**s, i
    return [[column(a, i) for i in range(4*n)] for a in range(4)]

def hessian(n, degree):
    # Count degrees of freedom for a real symmetric derivative tensor.
    # Each H S_i must be symmetric, also after differentiating in coordinate k.
    indices = range(4*n)
    variables = list(combinations_with_replacement(indices, degree))
    edges = {v: [] for v in variables}
    for s in pauli(n)[1:]:
        for i,j in product(indices, repeat=2):
            a, u = s[i]
            b, v = s[j]
            for rest in product(indices, repeat=degree-2):
                first = tuple(sorted((i, v)+rest))
                second = tuple(sorted((j, u)+rest))
                edges[first].append((a*b, second))
    seen = {}
    free = 0
    for v in variables:
        if v in seen:
            continue
        stack, seen[v], consistent = [v], 1, True
        while stack:
            u = stack.pop()
            for sign, w in edges[u]:
                value = sign*seen[u]
                if w not in seen:
                    stack.append(w)
                    seen[w] = value
                elif seen[w] != value:
                    consistent = False
        free += int(consistent)
    return free

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def trans(m):
    return list(zip(*m))

def apply(m, y):
    return [dot(row,y) for row in m]

def mul(m, p):
    return [[dot(row,col) for col in trans(p)] for row in m]

def add(*ms):
    return [[sum(row) for row in zip(*rows)] for rows in zip(*ms)]

def scale(k, m):
    return [[k*x for x in row] for row in m]

def sigma(s, y):
    return [sign*y[i] for sign,i in s]

def jets(n):
    indices = range(4*n)
    axes = range(4)
    symbols = pauli(n)
    eye = [[int(i==j) for j in indices] for i in indices]

    def flavor(a):
        # Complex matrix with integer entries, represented on real coordinates.
        def entry(i, j):
            if i//(2*n) != j//(2*n):
                return 0
            u,v = i//2 % n, j//2 % n
            re = ((a+4)*u+u*v+2*v+a) % 5-2
            im = (3*u+(a+2)*v+u*v+a+3) % 7-3
            return ((re,-im),(im,re))[i%2][j%2]
        return [[entry(i,j) for j in indices] for i in indices]

    cases = 0
    for k in range(7):
        d = flavor(k)
        g = add(eye,mul(trans(d),d))
        b = [flavor(k+a+1) for a in axes]
        w = [2*(k-2*a) for a in axes]
        dg = [add(scale(3*w[a],g),mul(trans(b[a]),g),mul(g,b[a])) for a in axes]
        for l in range(13):
            y = [((i+2)*(l+3)+k*i+i*i) % 11-5 for i in indices]
            assert any(y)
            gradients = [[((a+1)*(l+i)+k*i*i) % 7-3 for i in indices] for a in axes]
            gradients[0] = [0]*len(y)
            source = []
            for a in axes:
                term = [t+3*(w[a]//2)*u+v
                        for t,u,v in zip(gradients[a],y,apply(b[a],y))]
                source.append(sigma(symbols[a],term))
            gradients[0] = [-sum(z) for z in zip(*source)]
            j = [dot(y,apply(g,sigma(s,y))) for s in symbols]
            assert j[0]>0 and j[0]**2>=dot(j[1:],j[1:])
            div = sum(dot(y,apply(dg[a],sigma(s,y)))+
                      2*dot(y,apply(g,sigma(s,gradients[a])))
                      for a,s in enumerate(symbols))
            assert div==0
            cases += 1
    return cases

def raw():
    checks = 0
    for r in (Q(1,3),Q(2,3),Q(1),Q(2),Q(5,2)):
        t = r*r
        # A trip changes calibrated amplitudes by r in each slot.
        for n in (2,3,8):
            basis = range(n)
            labels = set(product(basis,repeat=2))
            assert {(i,(j+i)%n) for i,j in labels}==labels
            assert {(i,(0+i)%n) for i in basis}=={(i,i) for i in basis}
            x = list(range(1,n+1))
            split = [v*int(i==j) for i,v in enumerate(x) for j in basis]
            early = [t*z for z in split]
            late = [r*z for z in split]
            assert dot(early,early)-dot(late,late)==(t*t-t)*dot(x,x)
            before = dot(early,early)/(dot(early,early)+dot(late,late))
            assert 2*abs(before-Q(1,2)) == abs(t-1)/(t+1)
            assert early==[r*z for z in late]  # One extra blank also transported.
            checks += 1
    # A determinant-one holonomy with no positive invariant form.
    hol = [[Q(1,2),0],[0,Q(2)]]
    assert hol[0][0]*hol[1][1]==1 and hol[0][0]**2!=1
    # A nonunitary change of basis can instead conceal a positive invariant form.
    g = [[1,1],[1,2]]
    u = [[-1,-2],[1,1]]
    assert mul(trans(u),mul(g,u))==g and mul(trans(u),u)!=g
    return checks

def monomial(n):
    # Nonzero column entry is a fourth root of unity, encoded by exponent mod 4.
    return list(product(permutations(range(n)),product(range(4),repeat=n)))

def copy_test(u, v, w):
    # Compare (V tensor W) C e_j with C U e_j including their relative phases.
    p,q,r = u[0],v[0],w[0]
    if any((q[i],r[i])!=(p[i],p[i]) for i in range(len(p))):
        return False,False,False
    phase = {(b+c-a)%4 for a,b,c in zip(u[1],v[1],w[1])}
    return phase=={0},len(phase)==1,True

def copying():
    for n in (2,3,4):
        group = monomial(n)
        num = tuple(map(sum,zip(*(copy_test(u,u,u) for u in group))))
        assert num==(factorial(n),4*factorial(n),len(group))
        print(n,"labels, same unitary, exact / up to phase / dephased:",*num)
    group = monomial(2)
    num = tuple(map(sum,zip(*(copy_test(*g) for g in product(group,repeat=3)))))
    assert num==(2*4**4,2*4**5,2*4**6)
    print("Two labels, three separately chosen unitaries:",*num)
    # A rotation mixing labels leaks out of the matching-label space.
    u = (Q(3,5),Q(4,5))
    assert dot(u,u)==1 and 2*(u[0]*u[1])**2>0

if __name__ == "__main__":
    count = 0
    for n in (1,2,3,4):
        dims = (hessian(n,2),hessian(n,3))
        assert dims==(n*n,0)
        count += jets(n)
        print(n,"species, free Hessian / cubic coefficients:",*dims)
    print(count,"spinor jets satisfy causal current and divergence equations")
    print(raw(),"raw weight and blank-register comparisons, two holonomy examples")
    copying()
