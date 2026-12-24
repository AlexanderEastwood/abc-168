"""Integer checks for the short primitive pulse prescription. Python 3.9+."""
from itertools import product
from math import gcd, isqrt


def outer(x,y):
    return x*x,x*y,y*y


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def short(x,q):
    return tuple((a+q//2)%q-q//2 for a in x)


def psd(x):
    a,b,c=x
    return min(a,c)>=0 and a*c>=b*b


def pulses(p,n,h):
    q=p**n
    points={short(outer(x,y),q) for x,y in product(range(q),repeat=2)
            if x%p or y%p}
    actual={x for x in points if max(map(abs,x))<=h and gcd(*x)==1}
    expected={outer(x,y) for x,y in product(range(-isqrt(h),isqrt(h)+1),repeat=2)
              if gcd(x,y)==1}
    if p%4==1:
        expected|={tuple(-a for a in v) for v in expected}
    assert 2*h*h<q and actual==expected
    if p==7:
        assert (-3,0,0) in points
    if p%4==3:
        reached={(0,0,0)}
        todo=list(reached)
        while todo:
            x=todo.pop()
            for y in actual:
                z=add(x,y)
                if max(map(abs,z))<=h and z not in reached:
                    todo.append(z)
                    reached.add(z)
        assert reached=={x for x in product(range(-h,h+1),repeat=3) if psd(x)}
    print("mod",q,"H",h,"pulses",len(actual),"reachable PSD" if p%4==3 else "both signs",
          len(reached) if p%4==3 else "present")


if __name__=="__main__":
    for p,n in ((3,2),(3,3),(5,2),(7,2),(7,3),(11,2)):
        pulses(p,n,isqrt((p**n-1)//2))
