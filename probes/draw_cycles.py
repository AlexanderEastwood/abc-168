"""Draw the three edge-disjoint cycles in one coarse direction. Standard library."""
from math import cos, sin, pi
from pathlib import Path

def draw():
    parts=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 990 372" width="990" height="372" role="img">',
           '<title>Three seven-cycles distinguish hidden scale</title>',
           '<desc>From point zero, the three scales lead respectively to points one or six, two or five, and three or four. The cycles cover all 21 edges once.</desc>',
           '<rect width="990" height="372" rx="16" fill="#f3f6f7"/>',
           '<g font-family="DejaVu Sans, Arial, sans-serif" fill="#193343" text-anchor="middle">']
    def label(x,y,text,size=18,bold=False):
        parts.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{700 if bold else 400}">{text}</text>')
    seen=set()
    for i,(s,color) in enumerate([(1,'#036f73'),(4,'#364baf'),(2,'#ab4422')]):
        cx=165+i*330
        step=pow(s,-1,7)
        step=min(step,7-step)
        label(cx,36,f'Scale {s}',21,True)
        xy=[(cx+110*sin(j*2*pi/7),185-110*cos(j*2*pi/7)) for j in range(7)]
        for j in range(7):
            k=(j+step)%7
            x,y=xy[j]
            a,b=xy[k]
            seen.add(tuple(sorted((j,k))))
            stroke=6 if 0 in (j,k) else 2.4
            opacity=1 if 0 in (j,k) else 0.48
            parts.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{a:.2f}" y2="{b:.2f}" stroke="{color}" stroke-width="{stroke}" opacity="{opacity}"/>')
        for j,(x,y) in enumerate(xy):
            selected=j in (step,7-step)
            fill=('#193343' if j==0 else color) if j==0 or selected else '#ffffff'
            fg='#ffffff' if j==0 or selected else '#193343'
            parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="16.5" fill="{fill}" stroke="{color if j else fill}" stroke-width="1.5"/>')
            parts.append(f'<text x="{x:.2f}" y="{y+6:.2f}" font-size="17" fill="{fg}" font-weight="700">{j}</text>')
        label(cx,343,f'0 to {step} or {7-step}',19,True)
    assert len(seen)==21
    return chr(10).join(parts+['</g>','</svg>',''])

if __name__=='__main__':
    Path(__file__).with_name('cycles.svg').write_text(draw(),encoding='utf8')
