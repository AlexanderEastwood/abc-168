"""Generate the vector figure. Requires reportlab. Numerical illustration only."""
from math import exp
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor


def curves(a):
    s = exp(-a)
    w, p = [], s
    while s*2**len(w) < 2:
        w.append((p, 2**len(w)))
        p *= a/len(w)
    one = sum(p*max(0,1-s*t) for p,t in w)
    both = sum(p*q*max(0,1-s*(t+u)/2) for p,t in w for q,u in w)
    return 1-s, one, both


def draw():
    c = Canvas("profiles-figure.pdf", pagesize=(470,202), invariant=True)
    c.setTitle("Short-time total variation profiles")
    c.setAuthor("Alexander Eastwood")
    ink, grey, teal = map(HexColor, ("#183349", "#697581", "#007769"))
    xa, ya = lambda a: 32+65*a, lambda y: 29+150*y
    c.setFont("Helvetica",9)
    for j in range(5):
        b = j/4
        c.setFillColor(grey)
        c.drawRightString(26,ya(b)-3,f"{b:g}")
        c.setStrokeColor(HexColor("#C9D4D9"))
        c.setLineWidth(.5)
        c.line(xa(0),ya(b),xa(6),ya(b))
    for i in range(7):
        c.drawCentredString(xa(i),16,str(i))
    c.setFillColor(ink)
    c.setFont("Helvetica-Bold",9)
    c.drawString(32,190,"Total variation distance")
    c.setFont("Helvetica",9)
    c.drawCentredString(227,2,"Sum of reciprocal prime divisors")
    for k,col,ds,lw in [(0,ink,[],1.65),(1,grey,[4,3],1.2),(2,teal,[],2.0)]:
        c.setStrokeColor(col)
        c.setDash(ds)
        c.setLineWidth(lw)
        path=c.beginPath()
        for j in range(601):
            a=j/100
            (path.lineTo if j else path.moveTo)(xa(a),ya(curves(a)[k]))
        c.drawPath(path)
        c.setFillColor(col)
        c.setFont("Helvetica-Bold",8.7)
        c.drawString(428,ya(curves(6)[k])-3,("Step 2","Oriented","Step 3")[k])
    c.save()


if __name__ == "__main__":
    draw()
