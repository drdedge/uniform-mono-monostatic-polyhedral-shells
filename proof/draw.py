"""Optional, floating-point manuscript illustration. Redirect stdout to views.tex."""
import runpy
from math import sqrt
from pathlib import Path

base = Path(__file__).parent
v = runpy.run_path(str(base / "verify.py"))
p = v['parse']((base / "control.xyz").read_bytes())
faces = v['hull'](p)
dot, cross, mul = v['dot'], v['cross'], v['mul']


def unit(a):
    return mul(1/sqrt(dot(a, a)), a)


def view(camera, front):
    z = unit(camera)
    x = unit(cross((0, 0, 1), z))
    y = cross(z, x)
    light = unit(tuple(1.5*c + b - 0.5*a for a, b, c in zip(x, y, z)))

    def pt(i):
        return "(%.4f,%.4f)" % (dot(x, p[i])/1e11, dot(y, p[i])/1e11)

    print(r"\begin{tikzpicture}[x=2.25cm,y=2.25cm,line join=round]")
    for f, n in faces.items():
        if dot(n, z) <= 0:
            continue
        color = "blue!55!green!32!white" if f == (13, 82, 268) else (
            "black!%d" % (7 + int(34*(1 - max(0, dot(unit(n), light))))))
        print(r"\path[draw=black!70,line width=.16pt,fill=%s] %s--cycle;" %
              (color, "--".join(map(pt, f))))
    if front:
        print(r"\filldraw[fill=white,draw=black] (0,0) circle (1.8pt);")
        print(r"\fill (0,0) circle (.65pt);")
        print(r"\filldraw[fill=orange,draw=black] %s circle (2.2pt);" % pt(268))
    print(r"\end{tikzpicture}")


view(faces[13, 82, 268], True)
print(r"\qquad")
view((-1, 3, 2), False)
