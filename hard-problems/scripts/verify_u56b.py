"""Set B 검산. Python 3.10+, sympy, mpmath, numpy. 실행: python -B scripts/verify_u56b.py"""
from pathlib import Path
import re

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 42
m = mp.mpf
ROOT = Path(__file__).resolve().parents[1] / "tex"
SOL = {}
PROB = {}
checks = 0


def check(ok, info):
    global checks
    if not ok:
        raise AssertionError(info)
    checks += 1


def ident(expr):
    residual = sp.simplify(sp.trigsimp(expr))
    check(residual == 0, residual)


def close(x, y, tol="1e-27"):
    check(mp.almosteq(x, y, rel_eps=m(tol), abs_eps=m(tol)), (x, y))


def printed(value, token):
    """해설에 실제로 실린 십진수와 마지막 자리의 반 단위 이내에서 일치해야 한다."""
    pattern = r"(?<![\d.])" + re.escape(token) + r"(?!\d|\.\d)"
    check(re.search(pattern, SOL[item]), (item, "missing in TeX", token))
    digits = len(token.partition(".")[2])
    check(abs(value - m(token)) <= m("0.5") * 10**(-m(digits)), (item, value, token))


def structure():
    banned = (r"\documentclass", r"\begin{document}", r"\usepackage", r"\newcommand",
              r"\definecolor", r"\unit{", "$$", *"★☆×→≤≥°Ωμπθλε")
    for unit in (5, 6):
        titles = {}
        for prefix, directory, caption, env in (
            ("prob", "problems", "문항", "hardprob"),
            ("sol", "solutions", "해설", "hardsol"),
        ):
            path = ROOT / directory / f"{prefix}0{unit}b.tex"
            data = path.read_text(encoding="utf-8")
            check(data.splitlines()[0] == rf"\section*{{심화 보너스 {caption} (Set B)}}", path)
            check(not any(w in data for w in banned), path)
            stack = []
            for tag, name in re.findall(r"\\(begin|end)\{([^}]+)\}", data):
                if tag == "begin":
                    stack.append(name)
                else:
                    check(stack and stack.pop() == name, (path, name))
            check(not stack, path)
            depth = 0
            for c in re.sub(r"\\[{}]", "", data):
                depth += (c == "{") - (c == "}")
                if depth < 0:
                    raise AssertionError(path)
            check(depth == 0, path)
            blocks = data.split(r"\begin{" + env + "}")[1:]
            check(len(blocks) == 5, path)
            for i, block in enumerate(blocks, 6):
                code = f"{unit}.{i}"
                header, body = block.split("\n", 1)
                fields = re.findall(r"\{([^{}]+)\}", header)
                check(fields[0] == code and fields[-1] == f"{unit}-{i}", header)
                check(body.count("$") % 2 == 0 and body.count(r"\[") == body.count(r"\]"), code)
                if prefix == "prob":
                    check(len(fields) == 4 and fields[2] == "난이도 5/5", header)
                    check(re.findall(r"\\textbf\{\(([abc])\)\}", body) == list("abc"), code)
                    titles[code] = fields[1]
                    PROB[code] = body
                else:
                    check(len(fields) == 3 and fields[1] == titles[code], header)
                    steps = re.findall(r"\\stp\{(\d+)단계\.", body)
                    check(len(steps) >= 3 and list(map(int, steps)) == list(range(1, len(steps)+1)), code)
                    check(r"\boxed{" in body and body.count(r"\begin{caution}") == 1, code)
                    check(re.search(r"\\end\{caution\}\s*\\end\{hardsol\}\s*$", body), code)
                    SOL[code] = body


def p56():
    d, k, n = sp.symbols("d k n", positive=True)
    f = (1-k*sp.cos(d)**2)*sp.cos(d/n)**(2*n)
    grad = k*sp.sin(d)*sp.cos(d)/(1-k*sp.cos(d)**2) - sp.tan(d/n)
    ident(sp.diff(f, d)/(2*f) - grad)
    ident(sp.diff(f, d, 2).subs(d, 0) - 2*(k*(n+1)-1)/n)
    # 실제 복소 진폭을 각 투과축에 순서대로 투영한다.
    def chain(angle, q):
        x, y = m(1), mp.j*q
        for i in range(5):
            a = mp.pi/2 - angle*(4-i)/4
            c, s = mp.cos(a), mp.sin(a)
            u = x*c+y*s
            x, y = u*c, u*s
        return (abs(x)**2+abs(y)**2)/(1+q*q)

    q = m("0.5")
    opt = mp.findroot(lambda a: mp.diff(lambda b: chain(b, q), a), (1, m("1.3")))
    for r, best in [(q, opt), (mp.sqrt(m("0.8")), 0), (1, 0)]:
        peak = chain(best, r)
        check(all(chain(mp.pi*j/600, r) <= peak + m("1e-36") for j in range(301)), r)
    printed(mp.degrees(opt), "67.20082")
    printed(90-mp.degrees(opt), "22.79918")
    printed(mp.degrees(opt)/4, "16.80021")
    printed(chain(opt, q), "0.500786")
    spin = ((1+q)**2-(1-q)**2)/(2*(1+q*q))
    printed(spin*5*m("600e-9")/(2*mp.pi*3e8)*1e15, "1.27324")
    N = 10**8
    z = mp.findroot(lambda a: mp.sin(a)*mp.cos(a)/(q*q+mp.sin(a)**2*(1-q*q))
                    * (1-q*q)-mp.tan(a/N), mp.pi/2)
    close(N*(mp.pi/2-z), mp.pi/(2*(1-q*q)), "3e-8")
    close(N*(1-(1-(1-q*q)*mp.cos(z)**2)*mp.cos(z/N)**(2*N)), mp.pi**2/4, "4e-8")


def p57():
    j, n = sp.symbols("j n", positive=True, integer=True)
    r = sp.Symbol("rho", positive=True)
    t = 1/(1+n*r)
    dwell = t*((1+(n-j)*r)*(1+j*r)+(n-j)*j*r**2)
    ident(sp.summation(dwell, (j, 1, n-1)) - (n-1) - n*(n*n-1)*r*r*t/3)
    # 과도 상태는 경계 바로 앞의 진행 방향과 경계 번호. 양쪽 출구는 흡수 상태.
    def solve(count):
        angle = np.arctan(1.5)
        R = np.sin(2*angle-np.pi/2)**2
        Q = np.zeros((2*count, 2*count))
        exit_right = np.zeros(2*count)
        for i in range(count):
            for row, forward in ((i, 1-R), (count+i, R)):
                if i+1 < count:
                    Q[row, i+1] = forward
                else:
                    exit_right[row] = forward
                if i:
                    Q[row, count+i-1] = 1-forward
        A = np.eye(2*count)-Q
        prob = np.linalg.solve(A, exit_right)
        # 한 틈을 지난 후에만 시간이 증가한다. 투과 지시함수를 곱한 1차 모멘트.
        moment = np.linalg.solve(A, Q @ prob)
        return float(prob[0]), float(moment[0]/prob[0])

    for count in (2, 16, 102, 104):
        T, time = solve(count)
        rho = m(25)/144
        close(T, 1/(1+count*rho), "1e-12")
        close(time, count-1+count*(count**2-1)*rho**2/(3*(1+count*rho)), "1e-12")
        pol = (1-T)/(1+T)
        check((pol >= .9) == (count >= 104), count)
    printed(mp.degrees(mp.atan(1.5)), "56.30993")
    printed(count//2, "52")
    printed(pol, "0.900277")
    printed((1+T)/2, "0.526239")
    printed(time, "696.02367")
    printed((time-count+1)*.01, "5.93024")


def p58():
    a, b, r, th, t, nu = sp.symbols("a b r th t nu", positive=True)
    geom = sp.integrate(sp.sin(th)**3, (th, 0, sp.pi))
    ident(geom*sp.integrate(1/r**2, (r, a, b))/(8*sp.pi) - (1/a-1/b)/(6*sp.pi))
    ident(sp.integrate(2*sp.cos(th)*sp.sin(th), (th, 0, t)) - sp.sin(t)**2)
    xi = (1-sp.cos(nu*t))/nu**2
    ident(sp.diff(xi, t)**2+nu**2*xi**2-2*(1-sp.cos(nu*t))/nu**2)
    # 위도별 토크를 시간 적분하고, 두 회전 운동방정식의 행렬 지수로 응답을 구한다.
    J, k = m("1e-8"), m("2e-6")
    freq = mp.sqrt(2*k/J)
    period = 2*mp.pi/freq
    printed(period, "0.314159")
    printed(period/2, "0.157080")
    for T in (period, period/2):
        def torque(radius, charge):
            return mp.quad(lambda u: charge*m("1e-7")*12*mp.sin(u)**3/(2*radius*T), [0, mp.pi])
        ta, tb = torque(m(".04"), m("2e-6")), torque(m(".08"), -m("2e-6"))
        close(ta*T, m("4e-11"))
        close(tb*T, -m("2e-11"))
        A = mp.matrix([[0, 0, 1, 0, 0], [0, 0, 0, 1, 0],
                       [-k/J, k/J, 0, 0, ta/J], [k/J, -k/J, 0, 0, tb/J], [0]*5])
        x, y, u, v, _ = mp.expm(A*T)*mp.matrix([0, 0, 0, 0, 1])
        close(J*(u+v), (ta+tb)*T)
        energy = J*(u-v)**2/4+k*(x-y)**2/2
        if T == period:
            close(energy, 0)
        else:
            printed((u+v)*500, "1.00")
            printed(energy*1e14, "3.64756")


def p59():
    mu, b, Y, t = sp.symbols("mu b Y t", real=True)
    ident(sp.integrate((1-b*mu)*(mu-b)/2, (mu, -1, 1))+4*b/3)
    y = Y*sp.tanh(Y*t+sp.atanh(1/Y))
    ident(sp.diff(y, t)-Y**2+y**2)
    # 실험실의 방향 묶음마다 도플러 인자와 방향 코사인을 적용한다.
    def rate(eta):
        beta = mp.tanh(eta)
        def flux(mu):
            D = mp.cosh(eta)*(1-beta*mu)
            return D**2*(mu-beta)/(1-beta*mu)
        return m("0.1")*(5*flux(1)+mp.quadgl(flux, [-1, 1])/2)

    fixed = mp.findroot(rate, m("1.4"))
    check(rate(fixed-m(".01")) > 0 > rate(fixed+m(".01")), fixed)
    printed(mp.tanh(fixed), "0.600000")
    printed(-1/mp.diff(rate, fixed), "1.875")
    elapsed = mp.quadgl(lambda e: 1/rate(e), [0, mp.atanh(m(".5"))])
    close(elapsed, m(15)/4*(mp.atanh(m(".75"))-mp.atanh(m(".25"))))
    printed(elapsed, "2.69078")


def p510():
    X, s, b, k, c = sp.symbols("X s b k c", positive=True)
    gamma = (1+s*X)/(X**sp.Rational(1, 4)*sp.sqrt(1-X))
    ident(4*X*(1+s*X)*(1-X)*sp.diff(gamma, X)/gamma+1-3*(1+s)*X+s*X**2)
    omega = c*sp.sqrt(k*k+b*b)
    ident(sp.diff(omega, b)-c*c*b/omega)
    a, height, Z = m(".03"), m(".015"), 377
    kc = mp.pi/a

    def walls(ratio):
        wave = kc*ratio
        beta = mp.sqrt(wave**2-kc**2)
        E = lambda x: mp.sin(kc*x)
        Hx = lambda x: -beta*E(x)/(wave*Z)
        Hz = lambda x: -mp.j*kc*mp.cos(kc*x)/(wave*Z)
        P = mp.quadgl(lambda x: -E(x)*Hx(x)/2, [0, a])*height
        broad = mp.quadgl(lambda x: abs(Hx(x))**2+abs(Hz(x))**2, [0, a])
        narrow = height*(abs(Hz(0))**2+abs(Hz(a))**2)
        return m(".02")*mp.sqrt(ratio)*(2*broad+narrow)/(2*P)

    opt = mp.findroot(lambda r: mp.diff(walls, r), (2, 3))
    close(opt, 1+mp.sqrt(2))
    check(mp.diff(walls, m("1.9")) < 0, opt)
    for ratio, f, g, T in ((opt, "12.07107", "0.01414677", "0.753568"),
                            (m("1.9"), "9.500", "0.01464304", "0.746126")):
        loss = walls(ratio)
        printed(5*ratio, f)
        printed(loss, g)
        printed(mp.exp(-20*loss), T)


def p66():
    q, a, D, S, T, W = sp.symbols("q a D S T W", positive=True)
    v = 1/sp.sqrt(1+a*q*q)
    ident(sp.diff(q*v, q)-v**3)
    variance = W**2*(T-D)**2+W*(S-D)**2
    optimum = (W*T+S)/(W+1)
    ident(sp.diff(variance, D).subs(D, optimum))
    ident(variance.subs(D, optimum)-W**2*(S-T)**2/(W+1))
    # 문제에 주어진 반올림 측정값을 그대로 넣고 스넬 법칙의 광선 변위로 역검증한다.
    A, s, t = map(m, re.findall(r"([0-9]+\.[0-9]{6,})\\,\\mathrm\{cm\}", PROB[item]))
    n1 = m("1.5")
    p = 1/mp.sqrt(2-1/n1**2)
    K = (t-p**3*A)/(s-p*A)
    v2 = (mp.sqrt(4*K-3*p**2)-p)/2
    n2 = 1/mp.sqrt(2-1/v2**2)
    h2 = n2*(s-p*A)/(v2-p)
    h1 = n1*(A-h2/n2)

    def position(u):
        return sum(h*mp.tan(mp.asin(mp.sin(mp.atan(u))/n)) for h, n in ((h1, n1), (h2, n2)))

    close(mp.diff(position, 0), A)
    close(position(1), s)
    close(mp.diff(position, 1), t)
    printed(n2, "1.33333")
    printed(h1, "12.000")
    printed(h2, "40.000")
    # 단위구에서 두 직교 방향으로 실제로 회전한 뒤 검출면 교점을 미분한다.
    def spread(z):
        def in_plane(angle):
            u = mp.tan(mp.pi/4+angle)
            return position(u)-u*z

        def across(angle):
            y = mp.sqrt(2)*mp.tan(angle)
            u = mp.sqrt(1+y*y)
            return (position(u)/u-z)*y

        return mp.diff(in_plane, 0)**2+mp.diff(across, 0)**2

    best = mp.findroot(lambda d: mp.diff(spread, d), 25)
    close(best, (2*t+s)/3)
    printed(best, "24.83192")
    printed(mp.sqrt(spread(best))/100, "0.114386")


def p67():
    x, n, u, v, w, t = sp.symbols("x n u v w t", positive=True)
    A, B, C = 2*(1-1/n), (1-n**-3)/3, 3*(1-n**-5)/20
    ident(B/A-A**2/6-(-n*n+3*n-1)/(2*n*n))
    d = 2*(sp.asin(x)-sp.asin(x/n))
    sine = sp.series(sp.sin(d), x, 0, 7).removeO().expand()
    ident(sine.coeff(x, 5)-C+A**2*B/2-A**5/120)
    p, s = 3*u/4, -11*v/16+w*u/8
    f = t*(p-u*t**2)
    g = t*(s+v*t**4+w*t**2*(p-u*t**2))
    half = sp.Rational(1, 2)
    ident(sp.diff(f, t).subs(t, half))
    for z in (f, g):
        ident(z.subs(t, half)+z.subs(t, 1))
    ident(g.subs(t, half)+5*v/16-w*u/8)
    # 두 구면에서 접선 성분에 스넬 법칙을 직접 적용한다. 위치는 (높이, 축 좌표)이다.
    h, index = m(".15"), m("1.5")

    def refract(ray, normal, ratio):
        tangent = ratio*(ray-mp.fdot(ray, normal)*normal)
        return tangent+mp.sqrt(1-mp.fdot(tangent, tangent))*normal

    def ray_height(t, Z):
        x = h*t
        entry = mp.matrix([x, -mp.sqrt(1-x*x)])
        inside = refract(mp.matrix([0, 1]), -entry, 1/index)
        leave = entry-2*mp.fdot(entry, inside)*inside
        out = refract(inside, leave, index)
        return leave[0]+(Z-leave[1])*out[0]/out[1]

    t0, Z = mp.findroot(lambda t, z: (mp.diff(lambda y: ray_height(y, z), t),
                                     ray_height(t, z)+ray_height(1, z)), (.5, 1.49))
    radius = ray_height(t0, Z)
    check(max(abs(ray_height(m(i)/200, Z)) for i in range(201)) <= radius+m("1e-35"), Z)
    printed(t0, "0.501847")
    printed(Z*20, "29.8586692")
    printed(radius*20000, "4.734238")
    a, b, c = [m(str(e.subs(n, sp.Rational(3, 2)).evalf(46))) for e in (A, B, C)]
    U, W = b/a-a*a/6, b/a+a*a/3
    V = U**2-c/a+a*b/2-a**4/120
    close(V, -m(1)/24)
    printed((1-3*U*h*h/4-(-11*V/16+W*U/8)*h**4)*20/a, "29.8586763")
    printed((U*h**3/4+(-5*V/16+W*U/8)*h**5)*20000, "4.733643")


def p68():
    a, b, d, r, y = sp.symbols("a b d r y", positive=True)
    orbit = d/sp.cos(d*y/b)
    ident(sp.diff(orbit, y)**2-orbit**2*(orbit**2-d**2)/b**2)
    # y = sqrt(r^2-d^2) 치환으로 전환점의 적분 발산을 제거한다.
    ident(sp.diff(y+a*a/d*sp.atan(y/d), y)-(y**2+d**2+a**2)/(y**2+d**2))
    a = m(".3")
    R = a/10

    def wind(distance):
        impact = mp.hypot(distance, a)
        # 입사, 출사 양쪽의 극각 변화에서 직선의 극각 변화를 뺀다.
        angle = 2*mp.quad(lambda z: impact/(distance**2+z*z), [0, distance, mp.inf])
        return (angle-mp.pi)/(2*mp.pi)

    k = int(mp.floor(wind(R)))
    printed(k, "4")
    check(wind(R) > k > wind(2*R), k)
    edge = mp.findroot(lambda D: wind(D)-3, (R, 2*R))
    close(edge, a/mp.sqrt(48))
    printed(1000*mp.pi*(edge**2-R**2), "3.06305")
    d = a/8
    printed(mp.hypot(a, d)/a, "1.007782")
    printed(wind(d), "3.531129")
    # 진공의 공통 선형항을 소거한 뒤 잔여 광학 길이를 적분한다.
    delay = 2*mp.quad(lambda z: a*a/(z*z+d*d), [0, d, mp.inf])/300000000
    close(delay, mp.pi*a*a/(300000000*d))
    printed(delay*1e9, "25.13274")


def p69():
    r, C = sp.symbols("r C", positive=True)
    # 길이 단위 a, 세기 단위 I0. 누적 일률을 미분하여 원래 고리의 일률을 얻는다.
    z = -sp.sqrt(C)*(sp.sqrt(1+(1-C)*r**2)-1)/(1-C)
    ident(sp.diff(z, r)+sp.sqrt(C)*r/sp.sqrt(1+(1-C)*r**2))
    cos_theta = 1-2*C*r**2/(1+r*r)
    ident(-sp.diff(cos_theta, r)/(4*C)-r/(1+r*r)**2)
    ident((1-sp.diff(z, r)**2)/(1+sp.diff(z, r)**2)-cos_theta)

    def sag(x):
        return mp.sqrt(2)-mp.sqrt(2+x*x)

    def detector(x, L=3):
        # 법선 방향 반사 공식에서 얻은 출사 방향의 두 성분
        slope = mp.diff(sag, x)
        vr, vz = -2*slope/(1+slope**2), (1-slope**2)/(1+slope**2)
        return x+(L-sag(x))*vr/vz

    def intensity(x, L=3):
        scale = mp.diff(lambda y: detector(y, L), x)
        if not x:
            return 1/scale**2
        return x/((1+x*x)**2*detector(x, L)*scale)

    printed(-sag(1), "0.317837")
    printed(detector(1), "6.746663")
    printed(mp.diff(detector, 1), "9.662217")
    printed(intensity(0), "0.0363831")
    printed(intensity(1), "0.00383508")
    close(intensity(1, m("1e12"))/intensity(0, m("1e12")), m(1)/8, "1e-11")
    flux = mp.quadgl(lambda x: intensity(x)*detector(x)*mp.diff(detector, x), [0, 1])
    close(flux, m(1)/4)


def p610():
    d, a = sp.symbols("d a", real=True)
    w = [sp.expand_trig(sp.Rational(1, 3)+d*sp.cos(a+2*i*sp.pi/3)) for i in range(3)]
    ident(sum(w)-1)
    ident(sum((1-2*x)**2 for x in w)-sp.Rational(1, 3)-6*d*d)
    # p3=1-p1-p2 평면에서 각 반평면과 교차시킨 뒤 신발끈 공식으로 면적을 구한다.
    def clipped(weights):
        vertices = [np.array(v, dtype=float) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
        for j, bound in enumerate(2*weights):
            new = []
            for p, q in zip(vertices, vertices[1:]+vertices[:1]):
                if p[j] <= bound:
                    new.append(p)
                if (p[j] <= bound) != (q[j] <= bound):
                    new.append(p+(bound-p[j])/(q[j]-p[j])*(q-p))
            vertices = new
        return sum(p[0]*q[1]-p[1]*q[0] for p, q in zip(vertices, vertices[1:]+vertices[:1]))

    # 반사마다 다음 거울과 출구 중 먼저 도달하는 쪽으로 전진한다.
    def trace(p, weights):
        u = weights/np.linalg.norm(weights)
        x, v, length = p.copy(), -u, 0
        for count in range(4):
            exit_time = (1-x.sum())/v.sum() if v.sum() > 0 else np.inf
            hit = np.where(v < 0, -x/v, np.inf)
            if exit_time < min(hit):
                check((count == 3) == all(p < 2*weights), p)
                if count == 3:
                    check(np.allclose(x+exit_time*v, 2*weights-p), p)
                    close(length+exit_time, 2*np.linalg.norm(weights), "1e-12")
                return
            j = np.argmin(hit)
            x += hit[j]*v
            length += hit[j]
            v[j] *= -1
        raise AssertionError(p)

    rng = np.random.default_rng(610)
    for delta in (0, 1/6, .32, .25):
        areas = []
        for psi in np.linspace(0, 2*np.pi/3, 121):
            weights = 1/3+delta*np.cos(psi+2*np.pi*np.arange(3)/3)
            area = clipped(weights)
            areas.append(area)
            close(area, 2/3-6*delta**2+2*max(0, 2*max(weights)-1)**2, "1e-12")
            trace(rng.dirichlet([1., 1., 1.]), weights)
        close(min(areas), 2/3-6*delta**2, "1e-12")
        close(max(areas), 2/3-6*delta**2+2*max(0, 2*delta-1/3)**2, "1e-12")
    printed(np.degrees(np.arccos(1/(np.sqrt(3)*np.linalg.norm(weights)))), "27.93835")
    printed(min(areas), "0.291667")
    printed(max(areas), "0.347222")


if __name__ == "__main__":
    structure()
    print("TeX structure PASS")
    for item in SOL:
        before = checks
        globals()["p"+item.replace(".", "")]()
        print(f"{item} PASS ({checks-before} checks)")
    print(f"PASS {len(SOL)}/10, {checks} checks including TeX")
