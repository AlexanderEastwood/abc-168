"""Exact checks for axis.md. Rational examples are algebraic test inputs."""
from fractions import Fraction as Q
from random import Random

if not __debug__:
    raise RuntimeError("Use Python without -O.")

def direction(t):
    # The argument is the tangent of the signed half-angle.
    x, z = 2*t/(1+t*t), (1-t*t)/(1+t*t)
    assert x*x + z*z == 1
    return x,z

def leg(delta, root, scale, defect):
    ox,oz = direction(scale*delta)
    hx,hz = direction(-root*scale*delta)
    pe_ratio = 1-defect*delta**2
    gain = pe_ratio*(1-oz)/(1-hz)
    X,Z,b = ox-gain*hx, oz-gain*hz, 1-gain
    assert Z-b == (pe_ratio-1)*(1-oz)
    return X,Z,b

def check_pair(row0,row1):
    x,z,b = row0
    y,w,c = row1
    det = x*w-y*z
    m00,m01,m11 = x*x+z*z,x*y+z*w,y*y+w*w
    assert m00*m11-m01*m01 == det*det > 0
    norm2 = (b*b*m11-2*b*c*m01+c*c*m00)/(det*det)
    n1,nz = (b*w-c*z)/det,(x*c-y*b)/det
    assert norm2 == n1*n1+nz*nz
    return norm2,nz

rng = Random(168031)
for _ in range(256):
    # R=t^6 ensures rational square and cube roots.
    t = Q(rng.randint(4,9),10)
    root,eta = t**3,t**2
    scale = Q(rng.randint(2,19),10)
    defect = Q(rng.randint(1,29),10)
    delta = Q(1,rng.randint(100,1000))
    for k in (0,defect):
        rows = [leg(delta*eta**i,root,scale,k) for i in (0,1)]
        norm2,nz = check_pair(*rows)
        if k == 0:
            assert norm2 == nz == 1
        else:
            assert norm2 > nz > 1

    # Solve the limiting two-row system after rescaling.
    A = 2*scale*(1+1/root)
    K = 2*defect*scale**2
    bstar = 1-1/root**2
    n = K*(1-eta**4)/(A*(1-eta))
    shift = (K-A*n)/bstar
    assert eta*A*n+bstar*shift == eta**4*K
    assert shift == -K*(eta+eta**2+eta**3)/bstar > 0

print("Parallel-axis equality and perturbed directions: 256 rational pairs each")
print("Gram norm, fourth-order sign and limiting system: 256 rational tests")

# Independent endpoint diagnostic using the radial shooting code.
from contextlib import redirect_stdout
from io import StringIO
import math
from pathlib import Path
import runpy

with redirect_stdout(StringIO()):
    shooting = runpy.run_path(str(Path(__file__).with_name("check_rayfocus.py")))

def predicted():
    C,R,om = (shooting[k] for k in ("C","R","om"))
    eta = R**(1/3)
    integral = (1+math.sqrt(R))*om/(om**2+(C/2)**2)
    K = -shooting["a0"]*integral/(shooting["v0"]*om**2)
    return 2*K*(eta+eta**2+eta**3)/(1/R-1)

def measured(initial,steps):
    eps = initial
    x,W = 0.04*math.sqrt(eps),-0.05*math.sqrt(eps)
    rows = []
    for _ in range(2):
        F,out,inc,eps,x,W = shooting["run"](eps,steps,x,W,"axis")
        X = math.sin(out)-F*math.sin(inc)
        Z = math.cos(out)-F*math.cos(inc)
        rhs = 2*(math.sin(out/2)**2-F*math.sin(inc/2)**2)
        rows.append((X,Z,rhs))
    (x,z,b),(y,w,c) = rows
    det = x*w-y*z
    n1 = (b*w-c*z)/det
    shift = (x*c-y*b)/det
    return (2*shift+shift**2+n1**2)/initial**(4/3)

print(f"Predicted scaled excess: {predicted():.8f}")
print("Initial rate     Scaled excess")
for rate in [1e-3,1e-5,1e-7,1e-8]:
    low = measured(rate,600)
    high = measured(rate,1200)
    assert high>0 and abs(high-low)<2e-5
    print(f"{rate:.0e}{high:22.8f}")
assert abs(high-predicted())<2e-6
