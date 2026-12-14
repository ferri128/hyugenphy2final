"""단원 1, 2 Set B 독립 검산. Python 3.9+, SymPy, mpmath. 파일을 쓰지 않는다."""
from pathlib import Path
import re

import mpmath as mp
import sympy as sp

mp.mp.dps = 45
D = mp.mpf
pi, sqrt, quad = mp.pi, mp.sqrt, mp.quad
mu0 = 4 * pi * D("1e-7")
ROOT = Path(__file__).resolve().parents[1] / "tex"
answers = {}
counts = {"format": 0, "symbolic": 0, "numeric": 0, "printed": 0}


def check(condition, label, kind="numeric"):
    if not condition:
        raise AssertionError(label)
    counts[kind] += 1


def zero(expr):
    check(sp.simplify(expr) == 0, str(expr), "symbolic")


def close(a, b, tol="1e-30"):
    check(mp.almosteq(a, b, rel_eps=D(tol), abs_eps=D(tol)),
          f"{a} != {b} (tol={tol})")


def printed(key, *pairs):
    """해설에 실제로 기재된 단위로 환산한 값과 마지막 표시 자리의 반 단위 이내에서 비교."""
    for value, token in pairs:
        digits = len(token.partition(".")[2])
        found = re.search(r"(?<![0-9.])" + re.escape(token) + r"(?![0-9])", answers[key])
        check(found and abs(value - D(token)) <= D("0.5") * 10**(-D(digits)),
              f"{key}: {token} vs {value}", "printed")


def bisect(f, lo, hi):
    lo, hi = D(lo), D(hi)
    sign = mp.sign(f(lo))
    check(sign * f(hi) < 0, "invalid root bracket")
    for _ in range(135):
        mid = (hi + lo) / 2
        if sign * f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def structure():
    forbidden = (r"\documentclass", r"\begin{document}", r"\usepackage",
                 r"\newcommand", r"\definecolor", r"\unit", "$$")
    for unit in (1, 2):
        titles = {}
        for folder, prefix, env, word in (("problems", "prob", "hardprob", "문항"),
                                          ("solutions", "sol", "hardsol", "해설")):
            path = ROOT / folder / f"{prefix}0{unit}b.tex"
            src = path.read_text(encoding="utf-8")
            check(src.splitlines()[0] == rf"\section*{{심화 보너스 {word} (Set B)}}",
                  path, "format")
            check(not any(t in src for t in forbidden + tuple("★☆×→≤≥°Ωμπθλε")),
                  path, "format")
            stack = []
            for verb, name in re.findall(r"\\(begin|end)\{([^}]+)\}", src):
                if verb == "begin":
                    stack.append(name)
                else:
                    check(stack and stack.pop() == name, name, "format")
            check(not stack and src.count("{") == src.count("}")
                  and src.count("$") % 2 == 0, path, "format")
            bodies = src.split(r"\begin{" + env + "}")[1:]
            check(len(bodies) == 5, path, "format")
            for num, block in enumerate(bodies, 6):
                key = f"{unit}.{num}"
                head, body = block.split("\n", 1)
                title = re.findall(r"\{([^}]+)\}", head)[1]
                tag = "{난이도 5/5}" if prefix == "prob" else ""
                check(head == f"{{{key}}}{{{title}}}{tag}{{{unit}-{num}}}", head, "format")
                if prefix == "prob":
                    titles[key] = title
                    check(r"\begin{enumerate}[label=(\alph*)]" in body and
                          body.count(r"\item") == 3, key, "format")
                else:
                    check(titles[key] == title and r"\stp{1단계." in body
                          and r"\boxed{" in body and body.rstrip().endswith(
                              "\\end{caution}\n\\end{hardsol}"), key, "format")
                    answers[key] = body


def hall():
    n, p, u, v, B, e = sp.symbols("n p u v B e", positive=True)
    A, C, diff, P = n*u+p*v, p*v**2-n*u**2, p-n, u*v
    den = e*(A**2+diff**2*P**2*B**2)
    rho = (A+P*(n*v+p*u)*B**2)/den
    H = (C+diff*P**2*B**2)/den
    G = e*(n*u/(1+u**2*B**2)+p*v/(1+v**2*B**2))
    T = e*B*(-n*u**2/(1+u**2*B**2)+p*v**2/(1+v**2*B**2))
    zero(sp.cancel(G*rho + T*B*H - 1))
    zero(sp.cancel(-T*rho + G*B*H))
    zero(C-A*(v-u)-diff*P)
    zero(A**2-diff*C-n*p*(u+v)**2)
    charge = D("1.60e-19")
    a = 1680/charge
    c = -charge*a*a*59/70560
    d = 160/charge
    product = sqrt(-4*c/(59*d))
    delta = (c-d*product)/a
    total = sqrt(delta**2+4*product)
    ue, vh = (total-delta)/2, (total+delta)/2
    ne, ph = (a-d*vh)/total, (a+d*ue)/total
    # 원래 속도 방정식 4개에 Jx=1, Jy=0을 추가하여 직접 푼다.
    def fields(b):
        mat = mp.matrix([[1, ue*b, 0, 0, ue, 0], [-ue*b, 1, 0, 0, 0, ue],
                         [0, 0, 1, -vh*b, -vh, 0], [0, 0, vh*b, 1, 0, -vh],
                         [-charge*ne, 0, charge*ph, 0, 0, 0],
                         [0, -charge*ne, 0, charge*ph, 0, 0]])
        z = mp.lu_solve(mat, mp.matrix([0, 0, 0, 0, 1, 0]))
        return z[4], z[5]
    close(fields(sqrt(59)/2)[1], 0)
    close(fields(0)[0], D(1)/1680)
    x, y = fields(2)
    printed("1.6", (ne/10**21, "4.00"), (ph/10**21, "5.00"),
            (ue, "2.00"), (vh, "0.500"), (x*1000, "3.20022"), (y*1000, "-1.17615"))


def shells():
    r, R, t = sp.symbols("r R t", positive=True)
    F = ((r**2+R**2)*t-t**3/3)/(2*r**2*R**2)
    for big, small in ((r, R), (R, r)):
        zero(F.subs(t, r+R)-F.subs(t, big-small)-2*small/(3*big**2))
    c, d = sp.Matrix([1, sp.Rational(1, 2), sp.Rational(1, 3)]), sp.Matrix([1, 4, 9])
    p = c-6*d/98
    zero(d.dot(p))
    zero(c.dot(p)-p.dot(p))
    w = [D(str(sp.N(1000*v/p.norm(), 50))) for v in p]
    close(sum(v*v for v in w)*D("1e-4"), 100)
    # 위도별 원형 전류의 축상장을 합한다. 회전 전하의 한 띠는 dI=Q*w*d(cos theta)/(4*pi).
    def field(z, speeds):
        def ring(radius, speed):
            return mu0*D("1e-6")*speed/(8*pi)*quad(
                lambda x: radius**2*(1-x*x)/(radius**2+z*z-2*z*radius*x)**D("1.5"),
                [-1, 1])
        return sum(ring(D(i)/10, speed) for i, speed in enumerate(speeds, 1))
    close(field(D(".4"), w), 0)
    inner = field(D(".06"), w)
    close(inner, field(0, w))
    leak = field(D(".4"), w[:2]+[w[2]*D("1.01")])
    printed("1.7", *zip(w, ["941.716", "255.901", "-218.369"]),
            (inner*10**10, "6.64585"), (leak*10**13, "-2.04721"))


def polygon():
    # z는 무차원 높이의 제곱, q는 (pi/n)의 제곱이다.
    z, q = sp.symbols("z q", positive=True)
    s = 1-q/3-q**2/45
    ratio = s*(1+z)**sp.Rational(3, 2)/((s*s+z)*sp.sqrt(s*s+q+z))
    zero(sp.diff(ratio, q).subs(q, 0) + sp.Rational(1, 3)-1/(2*(1+z)))
    zero(sp.diff(ratio, q, 2).subs({q: 0, z: sp.Rational(1, 2)})/2+sp.Rational(1, 30))
    zero(sp.diff(ratio.subs(z, sp.Rational(1, 2)-3*q/20), q, 2).subs(q, 0))
    def crossing(n):
        u = pi/n
        a = u*mp.cot(u)
        return bisect(lambda y: a**2*(1+y)**3-(a*a+y)**2*(a*a+u*u+y), 0, 1)
    y = crossing(4)
    R = D(".1")
    side = pi*R/4
    field = 4*mu0*10/(4*pi)*quad(
        lambda x: side/(side**2+x*x+R*R*y)**D("1.5"), [-side, side])
    close(field, mu0*10/(2*R*(1+y)**D("1.5")))
    close((crossing(10000)-D(".5"))/(pi/10000)**2, D("-.15"), "1e-8")
    printed("1.8", (y, "0.4046517365"), (100*R*sqrt(y), "6.36122"),
            (field*10**6, "37.7422"))


def scatter():
    u, eta = sp.symbols("u eta")
    poly = 1-3*(1+eta)**2*u**2+2*u**3
    zero(poly.subs(eta, 0)-(1-u)**2*(1+2*u))
    zero(sp.diff(poly, eta).subs({eta: 0, u: 1})+6)
    rc = mp.root((mu0*2/(4*pi))/(D(".01")*D(".1")**2), 3)
    bc = sqrt(3)*rc
    # 세 실근으로 인수분해하고 sin^2 치환을 사용한다.
    def angle(eps):
        h = sqrt(3)*(1+eps)
        f = lambda x: 1-h*h*x*x+2*x**3
        a, b, c = (bisect(f, *pair) for pair in [(-1, 0), (0, 1), (1, 2)])
        integral = quad(lambda t: sqrt(2*b)*mp.sin(t)/sqrt(
            (b*mp.sin(t)**2-a)*(c-b*mp.sin(t)**2)), [0, pi/2])
        return b, 2*h*integral-pi
    b, chi = angle(D(".01"))
    close((angle(D("1e-12"))[1]-angle(D("1e-9"))[1])/mp.log(1000), 1, "1e-7")
    printed("1.9", (rc, "0.125992"), (bc, "0.218225"), (b, "0.8708506385"),
            (rc/b, "0.144677"), (chi, "3.16150"))


def focusing():
    t, s, lam = sp.symbols("t s lam", positive=True)
    zero(sp.trigsimp(sp.sin(2*t)**2+(1-sp.cos(2*t))**2-4*sp.sin(t)**2))
    zero(sp.limit(sp.sqrt(1-(1-s)**2)*sp.sin(2*sp.pi/(1-s))/s**sp.Rational(3, 2),
                  s, 0, dir="+")-2*sp.pi*sp.sqrt(2))
    zero(sp.diff(lam/s, s)+lam/s**2)
    v, omega = 10**5, 10**7
    L = 4*pi*v/omega
    delta = D("20e-6")*omega/(2*v)
    width = D(".55")
    axis = mp.root((delta/(sqrt(2)*2*pi))**2, 3)/width
    interior = delta/(pi*width)*sum(4/(n*sqrt(n*n-4)) for n in [3, 4])
    # 부호가 있는 두 직교 변위를 계산해 검출 반지름의 경계를 찾는다.
    def boundary(x):
        phase = omega*L/(v*x)
        return (1-x*x)*(mp.sin(phase)**2+(1-mp.cos(phase))**2)-4*delta**2
    edges = []
    for x in [D(".5"), D(2)/3, D(1)]:
        edges.append(bisect(boundary, x-D(".01"), x))
        if x < 1:
            edges.append(bisect(boundary, x, x+D(".01")))
    exact = (1+sum((-1)**(i+1)*x for i, x in enumerate(edges)))/width
    approx = axis+interior
    printed("1.10", (L, "0.125664"), (axis, "0.004238128"), (interior, "0.000512166"),
            *zip(edges, ["0.499954062", "0.500045950", "0.666571789",
                         "0.666761593", "0.997671690"]),
            (approx, "0.00475029"), (exact, "0.00474546"),
            (100*(approx/exact-1), "0.1019"))


def toroid():
    a, b, c, w, r, u, v = sp.symbols("a b c w r u v", positive=True)
    p = w*(b-w/2-c)/(b-a-w)
    q = w-p
    zero(p*(a+p/2)+q*(b-q/2)-c*w)
    zero(1/r-(u+v-r)/(u*v)-(r-u)*(r-v)/(u*v*r))
    # 길이는 적분 직전에 cm에서 m로 변환한다.
    def flux(bounds):
        intervals = [(D(i)/100, D(j)/100) for i, j in bounds]
        H = D(".05")
        close(H*sum(j-i for i, j in intervals), D(".002"))
        close(H*sum((j*j-i*i)/2 for i, j in intervals), D(".14")*D(".002"))
        return H*sum(quad(lambda x: mu0*500*2/(2*pi*x), [i, j]) for i, j in intervals)
    lo = flux([(12, 16)])
    hi = flux([(10, 12), (16, 18)])
    check(lo < flux([(11, 13), (15, 17)]) < hi, "toroid bounds")
    printed("2.6", (lo*10**6, "2.87682"), (hi*10**6, "3.00105"),
            (lo*100*150*1000, "43.1523"), (hi*100*150*1000, "45.0157"))


def pipe():
    u, q = sp.symbols("u q", positive=True)
    K = u**2/(1+u**2)**5
    zero(sp.diff(K, u)-2*u*(1-4*u**2)/(1+u**2)**6)
    b2 = 1/(q**2*(1+q**2+q**4+q**6))
    zero(1+q**10*b2-q**2*(1+b2))
    # 쌍곡함수식의 제곱을 q=exp(s)로 표현하여 q에 대한 원래 식과 대조한다.
    cosh = lambda power: (q**power+q**(-power))/2
    zero((1+q**5)**2*b2/4-cosh(sp.Rational(5, 2))**2/(4*cosh(1)*cosh(2)))
    zero(sp.diff(K, u).subs(u, sp.Rational(1, 2)))
    check(sp.diff(K, u, 3).subs(u, sp.Rational(1, 2)) > 0, "flat minimum")
    ker = lambda x: x*x/(1+x*x)**5
    close(quad(ker, [-mp.inf, 0, mp.inf]), 5*pi/128)
    a, h, speed = D(".02"), D(".6"), D(".5")
    sigma, thickness = D("5.8e7"), D(".001")
    # 자석의 고리 관통 선속을 미분한 뒤 원래의 차원 있는 z로 열률 적분
    flux = lambda z: mu0*a*a/(2*(a*a+z*z)**D("1.5"))
    def force(x):
        return sigma*thickness*speed/(2*pi*a)*quad(
            lambda z: mp.diff(flux, z-a*x)**2, [-h*a, h*a])
    x = bisect(lambda z: ker(h+z)-ker(h-z), ".1", h)
    s = bisect(lambda s: mp.cosh(5*s/2)/(2*sqrt(mp.cosh(s)*mp.cosh(2*s)))-h, 0, 2)
    close(x, h*mp.tanh(5*s/2))
    scale = 9*mu0**2*sigma*thickness/(8*pi*a**4)
    minimum = force(x)
    close(minimum, speed*scale*quad(ker, [-h-x, h-x]))
    check(minimum < min(force(0), force(h)), "pipe minimum")
    printed("2.7", (scale, "0.204989"), (D(".098")*128/(5*pi*scale), "3.89570"),
            (x, "0.409479"), (force(0)*1000, "6.11633"), (minimum*1000, "5.52214"))


def rings():
    k, alpha = sp.symbols("k alpha", positive=True)
    U = 1+(k-alpha)**2/(1-k**2)
    zero(sp.diff(U, k)+2*(1-alpha*k)*(alpha-k)/(1-k**2)**2)
    zero(sp.diff(U, k, 2).subs(k, alpha)-2/(1-alpha**2))
    zero((U-U.subs(k, 0))*(1-k**2)-k*((1+alpha**2)*k-2*alpha))
    L, phi, k0, a, m = map(D, [".001", ".01", ".8", ".05", ".1"])
    flux = mp.matrix([phi, D(".4")*phi])
    def currents(x):
        M = L*k0*mp.exp(-x*x/(2*a*a))
        return mp.lu_solve(mp.matrix([[L, M], [M, L]]), flux)
    def energy(x):
        return mp.fdot(flux, currents(x))/2
    x = bisect(lambda z: currents(z)[1], 0, 2*a)
    i, j = currents(x)
    close(j, 0)
    frequency = sqrt(mp.diff(energy, x, 2)/m)
    vout = sqrt(2*(energy(mp.inf)-energy(x))/m)
    vmid = sqrt(2*(energy(0)-energy(x))/m)
    printed("2.8", (100*x, "5.88705"), (i, "10.0"), (j, "0"),
            (frequency, "10.2773"), (vout, "0.400"), (vmid, "0.666667"))


def annulus():
    a, b, r, k = sp.symbols("a b r k", positive=True)
    integral = sp.integrate(r*(r-k/r)**2, (r, a, b))
    zero(sp.diff(integral, k).subs(k, (b*b-a*a)/(2*sp.log(b/a))))
    zero((k/a-a-b+k/b).subs(k, a*b))
    a, b, S, rate = D(".01"), D(".04"), 1000, 10
    # 연속 함수의 평균 제곱. 정현파 제곱의 한 주기 평균은 8점 등간격 합과 정확히 같다.
    def calc(k):
        def peak(r):
            return S*rate*abs(r-k/r)/2
        def heat(r):
            values = [rate*(r*r-k)*mp.cos(j*pi/4)/(2*r) for j in range(8)]
            return 2*pi*r*S*mp.fdot(values, values)/8
        return (pi*k*rate*1000, max(peak(a), peak(b)), quad(heat, [a, b])*1000)
    kp = (b*b-a*a)/(2*mp.log(b/a))
    pk, kk = calc(kp), calc(a*b)
    check(a*b < kp < b*b and pk[1] > kk[1] and pk[2] < kk[2], "heat vs peak")
    printed("2.9", *zip(pk, ["16.9964", "220.505", "18.2010"]),
            *zip(kk, ["12.5664", "150.000", "20.3659"]))


def winding():
    x, y = sp.symbols("x y", positive=True)
    zero(sp.chebyshevt(3, x)-4*x**3+3*x)
    zero(sp.chebyshevt(5, x)-16*x**5+20*x**3-5*x)
    # 이차 보간식의 하한을 x=sqrt(y)에서 직접 인수분해한다.
    h = sp.Rational(1, 2)
    Q = sp.sqrt(2)*(1-(y-h))+(4-2*sp.sqrt(2))*(y-h)**2
    zero(Q.subs(y, 1)-1)
    zero(Q.subs(y, h)-sp.sqrt(2))
    zero(sp.diff(Q-y**(-h), y).subs(y, h))
    quotient = sp.cancel((1-x*Q.subs(y, x**2))/((1-x)*(x-sp.sqrt(2)/2)**2),
                         extension=sp.sqrt(2))
    check(all(c > 0 for c in sp.Poly(quotient, x).all_coeffs()), "minorant", "symbolic")
    p = 1/(1+sqrt(2))
    weights = [(0, p), (pi/4, (1-p)/2), (-pi/4, (1-p)/2)]
    # 임의의 비영 고조파 두 개를 포함한 양쪽 활성 도선의 실제 파형으로 대조한다.
    def field(t):
        return mp.cos(t)/2+D(".23")*mp.cos(3*t)-D(".12")*mp.cos(5*t)
    def voltage(t):
        return 100*D(".1")*D(".2")*100*sum(
            w*(field(t+b)-field(t+b+pi)) for b, w in weights)
    for j in (3, 5):
        close(quad(lambda t: voltage(t)*mp.cos(j*t), [0, 2*pi]), 0)
    rms = sqrt(quad(lambda t: voltage(t)**2, [0, 2*pi])/(2*pi))
    close(rms, 400*p/sqrt(2))
    printed("2.10", (p, "0.414214"), ((1-p)/2, "0.292893"), (rms, "117.157"))


if __name__ == "__main__":
    structure()
    tests = {"1.6": hall, "1.7": shells, "1.8": polygon, "1.9": scatter, "1.10": focusing,
             "2.6": toroid, "2.7": pipe, "2.8": rings, "2.9": annulus, "2.10": winding}
    check(tests.keys() == answers.keys(), "missing problem or solution", "format")
    for key, test in tests.items():
        test()
        print(f"{key:>4} PASS  {test.__name__}")
    print(f"{len(tests)}/10 PASS  {counts}")
