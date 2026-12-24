"""Enclose elapsed times with integer square roots and composite Simpson weights.
Regenerate the static chart with --write. Normal verification is read-only.
"""
from math import isqrt
from fractions import Fraction as Q
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

V = 10**20
N = 10**5

def fixed(x):
    scaled = Q(x)*V
    assert scaled.denominator == 1
    return scaled.numerator

L = fixed('1.4')
K = fixed('.55775825694331')
assert K % 2 == 0
pairs = [tuple(map(fixed,row)) for row in (
    ('0','19.55850629488360','-.46718221623053'),
    ('.1','19.27247815388472','.82819791258475'))]

def bounds(t,b,J,m):
    # t,b,J,m in units 1/V. The polynomial under sqrt has units 1/V^4.
    v = t-b
    root = isqrt(v*V)
    c = (t-2*b-K//2)*V
    lo,hi = sorted((c+m*root,c+m*(root+1)))
    assert lo > 0
    a = v*((t+L)*lo+J*t*t)
    z = v*((t+L)*hi+J*t*t)
    assert z >= a > 5*V**4
    num = t*V*V
    return num//(2*(isqrt(z)+1)), num//(2*isqrt(a))+1

def step(i):
    t = i*(V//N)
    a,b = bounds(t,*pairs[0])
    c,d = bounds(t,*pairs[1])
    return a-d,b-c

# Accumulate integer weights on both sides of every two-step panel.
start,end = 70000,130000
unit = 3*N*(V//10**10)
offset = -11*unit//10
left = right = offset
# Two cubic Taylor remainders, one each for the integral and quadrature.
# Length <= 0.6 and mesh/radius = 1/2000. In units 10^-10 this is <=0.00075.
assert 2*Q(3,5)*Q(1,2000)**4*10**10 == Q(3,4000)
guard = unit*3//4000
assert guard*4000 == unit*3
curve = [(start,left,right)]
a,b = step(start)
for i in range(start+2,end+1,2):
    c,d = step(i-1)
    e,f = step(i)
    left += a+4*c+e
    right += b+4*d+f
    a,b = e,f
    assert left <= right and right-left < unit//1000000
    curve.append((i,left-guard,right+guard))

evidence = [70000,72000,81000,95000,112000,125000,130000]
for j,i in enumerate(evidence):
    _,a,b = curve[(i-start)//2]
    assert (b < -unit if not j%2 else a > unit)
    print("PASS t = %.2f   clock gap in [%+.3f, %+.3f] x 10^-10" %
          (i/N, (a*1000//unit)/1000, -((-b*1000)//unit)/1000))

# Find six rigorous short brackets before drawing their midpoints.
last = None
cross = []
for i,a,b in curve:
    sign = int(a>0)-int(b<0)
    if sign:
        if last and last[1] != sign:
            cross.append((last[0],i))
        last = (i,sign)
assert len(cross) == 6 and all(hi-lo <= 12 for lo,hi in cross)
print("PASS six separate crossing brackets in units of 1/100000",cross)

# Static figure from the midpoint enclosures. Use integer arithmetic for
# positions, so the SVG is reproducible without graphics dependencies.
def figure():
    ink,light,curve_color,accent = '#142e3b','#516772','#007b70','#bf4725'
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="598" viewBox="0 0 1120 598" role="img" aria-labelledby="title desc">',
        '<title id="title">Two falling clocks agree six times</title>',
        '<desc id="desc">An elapsed-time difference crosses zero six times. A seventh sample at the radius variable 1.12 reveals a negative difference.</desc>',
        '<rect width="1120" height="598" rx="18" fill="#f7faf9"/>',
        '<g font-family="Arial, Helvetica, sans-serif">']
    def label(x,y,txt,size,color=ink,weight=400,align="start"):
        lines.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{align}">{txt}</text>')
    def line(x,y,X,Y,color,width=1):
        lines.append(f'<line x1="{x}" x2="{X}" y1="{y}" y2="{Y}" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y,r,fill,stroke,width):
        lines.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{width}"/>')
    def X(i):
        return 96+960*Q(i-start,end-start)
    def num(q):
        n=round(100*q)
        return f'{n//100}.{n%100:02}'
    def Y(a,b):
        return 310-76*Q(a+b,2*unit)
    label(50,44,'ABC-168    /    THE FALLING CLOCK',16,curve_color,700)
    label(50,88,'Six matches can hide a difference in gravity',36,ink,700)
    label(50,125,'Clock 1 minus clock 2, in units of 10⁻¹⁰ model time',19,light)
    for j in range(-2,3):
        y=310-76*j
        line(96,y,1056,y,'#a1b3b8' if j==0 else '#dbe4e5',2 if j==0 else 1)
        label(75,y+6,('+' if j>0 else '')+str(j).replace('-','−'),17,light,400,'end')
    for i in range(start,end+1,10000):
        x=num(X(i))
        line(x,144,x,485,'#e2eaeb')
        label(x,509,'%.1f'%(i/N),17,light,400,'middle')
    label(576,542,'Shared curvature level, expressed as  t = 2 / R',18,ink,400,'middle')
    xy = ' '.join(num(X(i))+','+num(Y(a,b)) for i,a,b in curve[::50])
    lines.append(f'<polyline points="{xy}" fill="none" stroke="{curve_color}" stroke-width="4" stroke-linejoin="round"/>')
    for lo,hi in cross:
        x=num(X((lo+hi)//2))
        dot(x,310,8,'white',ink,3)
    i,a,b=curve[(112000-start)//2]
    x,y=num(X(i)),num(Y(a,b))
    line(x,310,x,y,accent,3)
    line('760',310,'776',310,accent,3)
    dot(x,y,8,accent,'white',2)
    label(766,221,'One more sample',19,accent,700,'middle')
    label(766,246,'reveals the gap',19,accent,700,'middle')
    line(x,261,x,298,accent,2)
    dot(120,573,6,'white',ink,2)
    label(137,579,'Same clock reading at the same curvature',17,light)
    dot(601,573,6,accent,'white',1)
    label(618,579,'Different readings at the same curvature',17,light)
    lines.extend(['</g>','</svg>'])
    return '\n'.join(lines)+'\n'

path = Path(__file__).with_name("crossings.svg")
if sys.argv[1:] == ["--write"]:
    path.write_text(figure(),encoding="utf-8")
assert path.read_text(encoding="utf-8") == figure()
print("PASS chart regenerated from enclosures")
