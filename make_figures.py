"""Recreate all figures locally with python3 make_figures.py. No TeX needed."""
from pathlib import Path
from itertools import product
from fractions import Fraction as Fr
from math import log, prod
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)
navy, teal, rust, grey = "#17365C", "#00786B", "#B54624", "#536677"
mist, pale, sand = "#E7EDF3", "#C8E9E1", "#F9DECA"
plt.rcParams.update({"text.usetex": False, "font.family": "DejaVu Serif",
    "mathtext.fontset": "dejavuserif", "font.size": 11, "pdf.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": grey,
    "text.color": navy, "xtick.color": grey, "ytick.color": grey,
    "axes.labelcolor": navy, "axes.axisbelow": True, "legend.frameon": False})


def panel(h=1.95, x=(0, 100), y=(0, 3)):
    fig, ax = plt.subplots(figsize=(7.0, h))
    ax.set(xlim=x, ylim=y)
    ax.axis("off")
    return ax


def save(name):
    plt.savefig(OUT / (name+".pdf"), bbox_inches="tight", pad_inches=.055,
                metadata={"CreationDate": None, "ModDate": None})
    plt.close()


def bar(ax, left, right, y, color=mist, height=.45, edge="white"):
    ax.add_patch(Rectangle((left, y-height/2), right-left, height,
                           edgecolor=edge, facecolor=color, lw=1))


def label(ax, x, y, s, color=navy, **kw):
    ax.text(x, y, s, ha="center", va="center", color=color, **kw)


def line(ax, a, b, y, col=grey, lw=1.3, **kw):
    ax.plot([a, b], [y, y], color=col, lw=lw, **kw)


def arc(ax, a, b, y, height, col=navy, **kw):
    u = np.linspace(0, np.pi, 101)
    ax.plot((a+b)/2-(b-a)/2*np.cos(u), y+height*np.sin(u), color=col, lw=1.35, **kw)


def charts(h=2.65):
    fig, ax = plt.subplots(figsize=(6.6, h))
    ax.grid(axis="y", color=mist)
    return ax


def phase():
    ax = charts(2.55)
    # The horizontal and vertical distances have no numerical interpretation.
    x = np.linspace(1, 2.35, 160)
    low = .44/x**2
    ax.fill_between(x, low[0], 1, color=pale)
    line(ax, 1, 2.35, low[0], teal, 1.2, ls="--")
    label(ax, 1.33, .535, r"$1/(8\beta_c^2)$", teal)
    ax.plot(x, low, color=teal, lw=2)
    ax.plot([1, 1], [.44, 1], lw=2, color=teal)
    line(ax, 0, 1, 0, navy, 2.8)
    ax.scatter([1], [0], s=45, edgecolor=navy, facecolor="white", zorder=4)
    label(ax, .43, .13, r"$f=0$")
    label(ax, 1.68, .775, "value undetermined", teal)
    ax.annotate(r"$1/(8\beta^2)$", xy=(1.37, .44/1.37**2), xytext=(1.58, .325),
                arrowprops={"arrowstyle": "->", "color": teal}, color=teal)
    ax.set(xlim=(0, 2.38), ylim=(-.05, 1.08), yticks=[0, 1],
           ylabel=r"$f(\beta)$", xticks=[0, 1, 2.34], xticklabels=["0", r"$\beta_c$", r"$\beta$"])
    save("phase")


def triangle():
    # u=exp(2 beta). With alpha=2 the odds on the three bonds are u^2,u^2,u.
    # Cancel the same spin-independent factor from every thermal weight.
    data = []
    states = list(product([-1, 1], repeat=3))
    for j in range(81):
        u = Fr(20+j, 20)
        odds = [u*u, u*u, u]
        mean = square = Fr(0)
        for signs in states:
            prob = prod((o if s > 0 else 1)/(1+o) for s, o in zip(signs, odds))
            z = num = Fr(0)
            for x, y, w in states:
                wt = prod(o for s, t, o in zip(signs, [x*y, y*w, x*w], odds) if s*t > 0)
                z += wt
                num += x*w*wt
            mean += prob*num/z
            square += prob*(num/z)**2
        a, b, c = [((o-1)/(o+1))**2 for o in odds]
        connection = c+(1-c)*a*b
        assert mean == square and mean <= connection
        data.append([log(u)/2, float(mean), float(square), float(connection)])
    x, y, z, v = np.array(data).T
    ax = charts(2.85)
    ax.plot(x, v, "--", c=rust, lw=1.7, label="revelation connectivity")
    ax.plot(x, y, color=navy, lw=2, label="averaged pair mean")
    ax.plot(x[::5], z[::5], "o", ms=5, mfc="white", mec=teal, label="averaged square")
    ax.set(xlabel=r"$\beta$  (binary, $\alpha=2$)", ylim=(-.03, 1), xlim=(-.01, .83))
    ax.legend(loc="upper left", fontsize=10)
    save("triangle")


def blocks():
    ax = panel()
    bar(ax, 0, 100, 2.62, navy)
    label(ax, 50, 2.62, r"parent  $L_m=K L_{m-1}$", "white")
    for i in range(6):
        bar(ax, i*100/6, (i+1)*100/6, 1.64, pale if i in [2, 3] else mist)
        label(ax, (i+.5)*100/6, 1.64, r"$L_{m-1}$")
    for a, b in [(100/3, 6), (200/3, 94)]:
        ax.plot([a, b], [1.4, .88], c=grey, lw=.8)
    for i in range(16):
        bar(ax, 6+5.5*i, 6+5.5*(i+1), .65, teal if i < 8 else navy)
    label(ax, 28, .1, r"$P^4$ grandchildren")
    label(ax, 72, .1, r"$P^4$ grandchildren")
    save("scales")
    ax = panel(1.95, (-17, 17), (-.7, 2.65))
    for sign in [-1, 1]:
        for i in range(1, 16):
            mid = sign*(i+.5)
            color = mist if i == 1 else teal if i < 4 else rust if i < 8 else navy
            bar(ax, mid-.5, mid+.5, 0, color, .65)
            if i in [1, 2, 4, 8, 15]:
                label(ax, mid, -.51, str(i), fontsize=9)
    for t, col, h in [(2, teal, .8), (4, rust, 1.48), (8, navy, 2.2)]:
        mid = 1+1.5*t
        arc(ax, -mid, mid, .34, h-.34, col)
        label(ax, 0, h+.21, "$t=%d$" % t, col, fontsize=10)
    label(ax, 0, 0, r"$g$", rust)
    save("bands")
    ax = panel(2.45, (0, 100), (-.2, 4))
    for y, left, right, desc in [(2.72, 27, 73, r"$b\geq M$"),
                                 (.62, 42, 58, r"$b<M$")]:
        for a, b, txt in [(0, left-2, "$a$"), (left+2, right-2, "$b$"),
                          (right+2, 100, "$c$")]:
            bar(ax, a, b, y, pale if txt != "$b$" or y > 1 else mist, .58)
            label(ax, (a+b)/2, y, txt)
        for x, txt in [(left, "$Q$"), (right, r"$P_{\rm bad}$")]:
            bar(ax, x-2, x+2, y, rust, .58)
            label(ax, x, y-.59, txt, rust, fontsize=10)
        label(ax, 7, y+.7, desc)
    for x in [27, 73]:
        arc(ax, x-9, x+9, 3.03, .45, teal)
    arc(ax, 24, 76, .93, .61, teal)
    label(ax, 50, 1.12, "$b+2$", teal)
    save("holes")
    ax = panel(1.8, (0, 100), (0, 3))
    for i in range(3):
        bar(ax, 26*i, 26*(i+1), 2.56, navy, .56)
        label(ax, 13+26*i, 2.56, r"$L_j$", "white")
    bar(ax, 78, 100, 2.56, sand, .56)
    label(ax, 89, 2.56, "remainder", rust, fontsize=10)
    for i, start in enumerate([63, 74]):
        y = 1.53-i
        bar(ax, start, start+26, y, pale, .55)
        bar(ax, start, start+15, y, teal, .55)
        label(ax, start+7.5, y, "overlap", "white", fontsize=9)
        label(ax, start-17, y, "translate %d" % (i+1))
    for x in [78, 89, 100]:
        ax.axvline(x, .065, .74, ls=":", color=grey, lw=.9)
    save("slides")


def edges():
    ax = panel(2, (-10, 10), (-.9, 3.25))
    bar(ax, -5, 5, 0, mist, .76)
    bar(ax, -3, 3, 0, pale, .76)
    line(ax, -10, 10, 0)
    for x in [-5, -3, 3, 5]:
        label(ax, x, -.61, "$%dk$" % x, fontsize=10)
    arc(ax, -9, -7, 0, .87, navy)
    arc(ax, -7, 7, 0, 2.42, rust)
    ax.scatter([-9, -7, 7], [0]*3, s=30, c=navy, zorder=4)
    label(ax, -8.45, 1.48, "preceding edge", fontsize=9)
    label(ax, 0, 2.86, "long jump", rust)
    label(ax, 0, .77, "central interval", teal, fontsize=10)
    save("bridge")
    ax = panel(2.35, (-6.3, 12.3), (0, 4.6))
    for y, d in [(2.98, 2), (.75, 7)]:
        bar(ax, .5, 5.5, y, pale, .55)
        line(ax, -6, 12, y)
        ax.scatter(range(-6, 13), [y]*19, s=12, c=navy, zorder=4)
        for x in range(1, 6):
            for target in [x-d, x+d]:
                if not 1 <= target <= 5:
                    arc(ax, x, target, y, 1.05, teal if target < 1 else rust)
        label(ax, 3, y-.56, "$n=5,\\ d=%d$" % d)
    save("surface")
    for name in ["balls", "clean"]:
        ax = panel(2.0, (-2.3, 22.3), (-.9, 3.15))
        line(ax, -2, 22, 0)
        for x in [4, 16]:
            bar(ax, x-1.5, x+1.5, 0, pale, .68)
            for s in [-1, 1]:
                arc(ax, x+s, x+3*s, 0, .65, teal)
            label(ax, x, -.61, r"radius $L$")
        for x in range(-2, 23):
            hidden = min(abs(x-4), abs(x-16)) <= 1
            ax.scatter([x], [0], s=25, fc="white" if hidden else navy, ec=navy, zorder=4)
        if name == "balls":
            for x, y in [(3, 17), (4, 16), (5, 15)]:
                arc(ax, x, y, 0, (y-x)*.15, rust, ls="--")
            label(ax, 10, 2.85, "edges to restore", rust)
        else:
            arc(ax, 4, 16, 0, 2.12, rust)
            label(ax, 10, 2.65, r"flagged, length $>R$", rust)
            label(ax, 10, .65, "revealed", fontsize=10)
        save(name)


def walls():
    ax = panel(2.1, (0, 32), (-.4, 3.45))
    for u, v, txt in [(1, 10, r"$[1,N]$"), (21, 30, r"$[2N+1,3N]$")]:
        bar(ax, u-.5, v+.5, 3.05, mist, .58)
        label(ax, (u+v)/2, 3.05, txt)
    for a, b, y, t in [(0, 6.5, 1.8, "+1"), (6.5, 25.5, .6, "-1"), (25.5, 32, 1.8, "+1")]:
        line(ax, a, b, y, teal if y > 1 else rust, 2.5)
        label(ax, (a+b)/2, y+.36, "$"+t+"$")
    for x, t in [(6.5, "$K$"), (25.5, "$H$")]:
        ax.plot([x, x], [.6, 2.75], color=grey, ls=":")
        label(ax, x, .23, t)
    ax.scatter([2, 5, 9, 17, 18, 23, 27], [-.19]*7, c=navy, marker="D", s=25)
    save("cuts")
    ax = panel(1.92, (-3, 16), (-1, 2.65))
    for x in range(16):
        bar(ax, x-.5, x+.5, 1, pale if x < 8 else sand if x <= 10 else mist, .7)
        label(ax, x, 1, str(x), fontsize=9)
    for x, s in [(3.5, "first half"), (11.5, "second half")]:
        label(ax, x, 1.76, s)
    for x, t in [(-1, "$A$"), (10, "$C$")]:
        bar(ax, x-1.5, x+1.5, -.14, navy, .57)
        label(ax, x, -.14, t, "white")
    label(ax, 7.5, 2.39, r"candidate cut offsets from $u$")
    label(ax, 4, -.14, "spin windows", fontsize=10)
    save("bits")
    ax = charts(2.6)
    for d in range(1, 13):
        starts = [i for i in range(1-d, 6) if (1 <= i <= 5) != (1 <= i+d <= 5)]
        assert len(starts) == 2*min(d, 5)
        ax.bar(d, len(starts), width=.64, color=teal if d <= 5 else navy)
    ax.set(xticks=range(1, 13), xlabel=r"bond length $r$", ylabel="crossing edges",
           yticks=range(0, 11, 2), ylim=(0, 11))
    save("crossings")


def parity():
    ax = charts(2.6)
    states = list(product([-1, 1], repeat=4))
    for constraint, col, marker, desc in [(False, navy, "o", "uniform"),
                                         (True, rust, "D", "product fixed at +1")]:
        data = []
        for t in [Fr(i, 8) for i in range(-7, 8)]:
            z = num = Fr(0)
            for x in states:
                if constraint and prod(x) != 1:
                    continue
                w = 1+t*x[0]*x[1]
                z += w
                num += w*x[2]*x[3]
            assert num/z == (t if constraint else 0)
            data.append((float(t), float(num/z)))
        ax.plot(*zip(*data), color=col, marker=marker, markersize=4, label=desc)
    ax.set(xlabel=r"tilt $\tanh d$ on pair $12$", ylabel=r"mean on pair $34$",
           xlim=(-1, 1), ylim=(-1, 1), xticks=[-1, -.5, 0, .5, 1])
    ax.legend(loc="upper left", fontsize=9)
    save("parity")


if __name__ == "__main__":
    phase()
    triangle()
    blocks()
    edges()
    walls()
    parity()
