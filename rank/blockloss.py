"""Exact symbolic estimates for the four blocks of the reciprocal family."""
from sympy import Matrix, symbols, eye, diag, cancel, factor
from ranks import sector, cross, stack
n, a = symbols('n a', positive=True)
d=(a,1,1/a)
E=diag(*d)
k=Matrix([0,n,0])
x=symbols("x:18")
U,V=Matrix(3,3,x[:9]), Matrix(3,3,x[9:])
def rows(sign):
    P=diag(1,1,1) if sign==1 else diag(1,-1,-1)
    u,v=P*U*P,P*V*P
    z=stack(u.reshape(9,1),v.reshape(9,1))
    C,R=sector(d,sign*k,3)
    db=-sign*cross(k)*u-eye(3)*u.trace()+u.T
    ds=v-E*db.T
    ds=(ds+ds.T)/2
    dt=(E.inv()*(db+v*E.inv())).trace()
    dh=(ds-E*(E.inv()*ds).trace()/4)*k
    fr=Matrix([v[0,1]-v[1,0],v[0,2]-v[2,0],v[1,2]-v[2,1]])
    return [C*z,stack(*R)*z,stack(k*dt,dh),fr]

C,R,G,F=rows(1)
D,T,H,Q=rows(-1)

Bs={}
for p in [1,-1]:
 M=stack(C,p*D,R-p*T,G+p*H,F,p*Q).jacobian(x).applyfunc(cancel)
 for s in [1,-1]:
    cols=[j for j in range(18) if (1 if (j//3%3==1)==(j%3==1) else -1)==s]
    Bs[s,p]=M[:,cols]
# Orthogonality of the four sets of outputs, even within each row class.
groups = [(0,14),(14,20),(20,26),(26,32),(32,38),(38,44),(44,50)]
for key,B in Bs.items():
    for other,A in Bs.items():
        if key<other:
            for start, stop in groups:
                assert (B[start:stop,:].T*A[start:stop,:]).applyfunc(cancel).is_zero_matrix
print("The four ranges are orthogonal in each row class.")
spec={
 (1,1):([1,4,6,16,22,28,34,39,42,45],
        2048*n**5*(a-1)**6*(a*a+1)*(a*a+a+1)/(3*a**5),
        [3,3,4,5,3,3,1,1,-1,1]),
 (-1,1):([0,2,3,5,15,43,44,46],-8*n**3*(a+1)**2/a,[0,0,1,1,1,0,1,1]),
 (1,-1):([1,4,6,14,17,19,20,23,25,45],
        16384*n**3*(a-1)**2*(a+1)**2*(a*a+1)*(4*(a-1)**2+a*n*n)/a**4,
        [0,1,0,0,1,0,0,0,0,1]),
 (-1,-1):([0,2,3,5,18,41,44,46],8*n**3*(a+1)**2/a,[0,0,1,1,1,0,1,1])}
c=128*(a-1)**3*(a+1)/(3*a**2)
leading={16:4*c,22:c*(11*a*a+9*a+11)/a,28:8*c,34:-6*c*(a*a-a+1)/a}
for key,(ids,det,expected) in spec.items():
    B=Bs[key]
    L=B[ids,:]
    assert cancel(L.det(method='domain-ge')-det)==0
    degree=det.as_poly(n).degree()
    powers=[]
    for j,r in enumerate(ids):
        cof=[L.minor_submatrix(j,i).det(method='domain-ge').as_poly(n) for i in range(B.cols)]
        powers.append(max(q.degree() for q in cof)-degree)
        if r in leading:
            assert key==(1,1)
            assert cof[2].degree()==max(q.degree() for q in cof)
            assert cancel(cof[2].LC()-leading[r])==0
    assert powers==expected
    print("Block",key,"rows",ids)
    print("Determinant",factor(det))
    print("Inverse column powers bounded above by",powers)
    if key==(1,1):
        # No discarded row can copy a retained reality row.
        assert all(B[r,:].is_zero_matrix or r in ids or
                   any(B[r,:]==s*L[j,:] for j in (0,1,2,9) for s in (1,-1))
                   for r in range(50))
        print("Each retained reality row can be excited alone.")
