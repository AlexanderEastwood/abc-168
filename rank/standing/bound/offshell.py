"""Direct third harmonic evolution with arbitrary quadratic defects.
Uses only python-flint. Coordinates are the ones in cubic_witness.md.
"""
from flint import fmpq_mpoly_ctx as Ring
from itertools import product

I=range(3)
ij=list(product(I,repeat=2))
sectors=(1,-1)
modes=((0,0),(1,-1),(1,1),(2,2),(2,4),(3,3))
# Label by amplitude, frequency and Taylor degree. Variables p,s,c stand for
# normalized frequency, sine and cosine. All 108 field corrections are free.
labels=[(h,d,n,field,a,b) for h in sectors for d,n in modes[3:]
        for field in ('x','e') for a,b in ij]
assert len(labels)==108
R=Ring.get(('p','s','c')+tuple('z'+str(i) for i in range(len(labels))))
p,s,c,*unknowns=R.gens()
index={key:q+3 for q,key in enumerate(labels)}
Z=R.constant(0)


def cofactor_term(X,Y):
    # Cross the two adjacent rows. The second variation is the sum over both orders.
    return [X[3*((a+1)%3)+(b+1)%3]*Y[3*((a+2)%3)+(b+2)%3]
           -X[3*((a+1)%3)+(b+2)%3]*Y[3*((a+2)%3)+(b+1)%3] for a,b in ij]


def mixed(X,Y):
    return [x+y for x,y in zip(cofactor_term(X,Y),cofactor_term(Y,X))]


def metric(X,Y):
    return [sum((X[3*a+j]*Y[3*b+j] for j in I),Z) for a,b in ij]


def gauss(X,Y):
    return [sum((X[3*j]*Y[3*j+1]-X[3*j+1]*Y[3*j] for j in I),Z)]


def combine(X,Y,func,j):
    out={}
    for (d,n,k),u in X.items():
        for (a,m,l),v in Y.items():
            if k+l!=j or (d+a,n+m) not in modes: continue
            key=(d+a,n+m,j)
            val=func(u,v)
            if key in out: val=[A+B for A,B in zip(out[key],val)]
            out[key]=val
    return out


def curl_add(C,Y,h,j):
    for (d,n,k),M in Y.items():
        if j!=k or n==0: continue
        L=[-t for t in M[3:6]]+M[:3]+[Z]*3
        C[d,n,j]=[a+h*n*p*b for a,b in zip(C[d,n,j],L)]


def initial(h,field):
    D={(0,0,0):[R.constant(int(i==j)) for i,j in ij]}
    for n in (-1,1):
        a,b=(s-p*c-p**2*s,h*n*p*(s-p*c)) if field=='x' else (-s+p*c-p**3*c,h*n*p**3*s)
        D[1,n,0]=[a,b,Z,b,-a,Z,Z,Z,Z]
    for d,n in modes[3:]:
        D[d,n,0]=[unknowns[index[h,d,n,field,i,j]-3] for i,j in ij]
    return D


def evolve(h):
    X=initial(h,'x')
    E=initial(h,'e')
    B,C={},{}
    sp={}
    r=[]
    for j in range(4):
        B.update(combine(X,X,cofactor_term,j))
        curl_add(B,X,h,j)
        G=combine(E,B,metric,j)
        M=G[3,3,j]
        r.append((M[1]+M[3])/2)
        # Fixed-chart seed must equal the recentered expression b^q M(p/b),
        # b=(1-3t)^(-1/3), q=1 for X or 2 for E. Test through degree three.
        for field,q in [(X,1),(E,2)]:
            for n in (-1,1):
                start=field[1,n,0]
                for entry,actual in zip(start,field[1,n,j]):
                    predicted=entry
                    for l in range(j):
                        dot=(predicted.derivative(0)+c*predicted.derivative(1)
                             -s*predicted.derivative(2))
                        predicted=((q+3*l)*predicted-p*dot)/(l+1)
                    assert predicted==actual
        if j==3: break
        C.update(combine(B,B,cofactor_term,j))
        dx=combine(E,E,cofactor_term,j)
        de=combine(X,C,mixed,j)
        curl_add(de,C,h,j)
        if j==0:
            detE=combine(E,dx,metric,0)
            detB=combine(B,C,metric,0)
            gx=combine(X,E,gauss,0)
            for n in (2,4):
                q=(2,n,0)
                sp[h,n,'G']=gx[q][0]+h*n*p*E[q][8]
                sp[h,n,'V']=(G[q][3]-G[q][1])/2
                sp[h,n,'H']=detE[q][0]-detB[q][0]
        for d,n in modes:
            X[d,n,j+1]=[x/(j+1) for x in dx[d,n,j]]
            E[d,n,j+1]=[x/(j+1) for x in de[d,n,j]]
    return r,sp


def weights(res,sp):
    # Recover multipliers by a distinct choice of pivots E22, E33 and E12.
    # Keep two independent sectors throughout. Any failed polynomial division
    # would expose an inverse frequency or a missing constraint.
    result={}
    for h in sectors:
        for n in (2,4):
            for kind,i,j in [('H',1,1),('G',2,2),('V',0,1)]:
                q=index[h,2,n,'e',i,j]
                a=sp[h,n,kind]
                coef,rem=divmod(res.derivative(q),a.derivative(q))
                assert not rem
                result[h,n,kind]=coef
                res-=coef*a
    assert not any(res.degrees()[3:]),'some free fields did not cancel'
    return res,result


def build():
    rp,cp=evolve(1)
    rm,cm=evolve(-1)
    T=[x-y for x,y in zip(rp,rm)]
    sp={**cp,**cm}
    row0=T[2]-4*T[1]+(9*p**2+4)*T[0]/2
    row1=3*T[3]-18*T[2]+(60+9*p**2)*T[1]/2-(8+27*p**2)*T[0]
    A,wa=weights(row0,sp)
    B,wb=weights(row1,sp)
    return row0,row1,T,sp,A,B,wa,wb


if __name__=='__main__':
    row0,row1,T,sp,A,B,wa,wb=build()
    print('First-order seed evolution agrees with recentering through degree three.')
    print('free field coefficients',len(labels),'spatial constraints',len(sp))
    print('third harmonic forcing, prior to imposing the unit circle')
    print('A =',A)
    print('B =',B)
    target=-4*p**6*((2*p*p*c-5*p*s)*(s*s+c*c)+3*c*s*s)
    assert A==target
    assert B==-p*(A.derivative(0)+c*A.derivative(1)-s*A.derivative(2))
    assert row0==A+sum(wa[key]*C for key,C in sp.items())
    assert row1==B+sum(wb[key]*C for key,C in sp.items())
    print('Verified row0 = A + sum WA*C and row1 = B + sum WB*C, as polynomial identities.')
    print('Spatial weights (sector, harmonic, constraint) WA ; WB')
    for key in sp:
        print(key,wa[key],';',wb[key])

    # Recover the metric rows, including the derivative weighting.
    # y=(T,sp), rows u,v are the actual maps giving A=u.y and B=v.y.
    D1=[(9*p**2+4)/2,-4,1,0]
    D2=[-8-27*p**2,(60+9*p**2)/2,-18,3]
    # Apply the recentering derivative to each coefficient of the first identity.
    # The output harmonic has weight four.
    derived=[R.constant(0) for _ in range(4)]
    for j,co in enumerate(D1[:3]):
        co=co+Z
        derived[j]-=(4+3*j)*co+p*co.derivative(0)
        derived[j+1]+=(j+1)*co
    assert derived==D2
    print('Differentiating the first recentered combination gives the second row.')
    y=T+list(sp.values())
    u=D1+[-wa[k] for k in sp]
    v=D2+[-wb[k] for k in sp]
    assert sum(x*z for x,z in zip(u,y))==A
    assert sum(x*z for x,z in zip(v,y))==B

    circle=s*s+c*c-1
    f=(2*p*p+3*s*s)*c-5*p*s
    g=-p*c+(1-2*p*p-9*s*s)*s
    H=c*f-s*g
    assert (A+4*p**6*f)%circle==0
    assert (B+6*A-4*p**7*g)%circle==0
    assert ((p*c+6*s)*A+s*B+4*p**7*H)%circle==0

    # Attempt to evade the signal by satisfying only the four projected
    # metric rows, with no initial spatial equations.
    from flint import fmpq as Rat
    example={0:1,1:0,2:1}
    for (h,d,n,field,i,j),idx in index.items():
        choose=field=='e' and i==j and ((n==2 and i in (0,2)) or (n==3 and i==0))
        example[idx]=Rat(-8,5) if choose else 0
    print('Counterexample to dropping the spatial equations at p=1, s=0, c=1')
    print('T =',[w.subs(example) for w in T])
    print('row0,row1,A,B =',[w.subs(example) for w in (row0,row1,A,B)])
    assert all(w.subs(example)==0 for w in T)
    assert [w.subs(example) for w in (row0,row1,A,B)]==[0,0,-8,44]
    for key,w in sp.items():
        h,n,kind=key
        value=w.subs(example)
        assert value==({'G':-h*Rat(16,5),'V':0,'H':Rat(14,5)}[kind] if n==2 else 0)
        if value:
            print(key,value)
