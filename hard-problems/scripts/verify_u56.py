"""py -B scripts/verify_u56.py  (Python 3.10+, SymPy, mpmath).
해설의 반올림 수치는 해당 문항의 TeX에서 직접 확인한다.
"""
from pathlib import Path
import re

import sympy as s
import mpmath as m

m.mp.dps = 40
root = Path(__file__).resolve().parents[1] / "tex"
solutions = {}
count = 0


def check(condition, detail):
    global count
    if not condition:
        raise AssertionError(detail)
    count += 1


def eq(left, right=0):
    """기호 항등식."""
    residual = s.simplify(s.trigsimp(left - right))
    check(residual == 0, residual)


def close(left, right, tol="1e-27"):
    check(abs(left-right) < m.mpf(tol), (left, right))


def printed(value, literal):
    # 마지막 자리의 반 단위 이내인지, 해설에도 그 표기가 있는지 확인
    places = len(literal.partition(".")[2])
    check(literal in solutions[current], (current, literal))
    close(value, m.mpf(literal), m.mpf(".50000001") * 10**(-places))


def tex_check(unit):
    for kind, folder in [("prob", "problems"), ("sol", "solutions")]:
        name = f"{kind}0{unit}.tex"
        src = (root / folder / name).read_text(encoding="utf-8")
        check(src.startswith(r"\unit{") and
              src.splitlines()[0].endswith(r"\label{" + f"{kind}:ch{unit}" + "}"), name)
        check(not set("★☆×→≤≥°Ωμπθλε").intersection(src), name)
        check(not re.search(r"\\(?:documentclass|usepackage|newcommand|definecolor|begin\{document\})|\$\$", src), name)
        stack = []
        for op, env in re.findall(r"\\(begin|end)\{(\w+\*?)\}", src):
            if op == "begin":
                stack.append(env)
            else:
                check(stack.pop() == env, name)
        check(not stack, name)
        depth = 0
        for brace in re.findall(r"(?<!\\)[{}]", src):
            depth += 1 if brace == "{" else -1
            if depth < 0:
                raise ValueError(name)
        check(depth == 0 and src.count("$") % 2 == 0, name)
        blocks = src.split(r"\begin{hard"+kind+"}")[1:]
        check(len(blocks) == 5, name)
        if kind == "prob":
            titles = []
        for j, block in enumerate(blocks, 1):
            key = f"{unit}.{j}"
            fields = re.findall(r"\{([^{}]*)\}", block.splitlines()[0])
            check(fields[0] == key and fields[-1] == f"{unit}-{j}", fields)
            if kind == "prob":
                titles.append(fields[1])
                check(fields[2] in ("난이도 4/5", "난이도 5/5"), fields)
                check(re.findall(r"\\textbf\{\(([abc])\)\}", block) == list("abc"), key)
            else:
                check(fields[1] == titles[j-1], fields)
                check(re.findall(r"\\stp\{\d단계\. \(([abc])\)", block) == list("abc"), key)
                check(r"\boxed{" in block and re.search(r"\\end\{caution\}\s*\\end\{hardsol\}", block), key)
                solutions[key] = block


u, x, y, z, t, r, a, b, p, n, g = s.symbols("u x y z t r a b p n g", positive=True)
M = m.mpf
rad, deg = m.radians, m.degrees


def sail():
    R = s.Symbol("R", positive=True)
    normal = s.Matrix([s.sqrt(1-u*u), 0, u])
    beam = s.Matrix([0, 0, 1])
    reflected = beam-2*u*normal
    eq(reflected.dot(reflected), 1)
    force = u*(beam-R*reflected)
    eq(force[0], 2*R*u**2*s.sqrt(1-u*u))
    eq(force[2], (1-R)*u+2*R*u**3)
    eq(force.dot(s.Matrix([-u, 0, normal[0]])), (1-R)*u*normal[0])
    eq(force[2].diff(u), 1-R+6*R*u*u)
    eq(force[0].diff(u)*normal[0], 2*R*u*(2-3*u*u))
    low = m.findroot(lambda v: v*(1-M(".8")*(1-2*v*v))-M("1.1163264"), .8)
    high = M(".170")/M(".2")
    check(m.sqrt(M(2)/3) < low < high < 1, "sail bounds")
    printed(low, "0.84")
    printed(high, "0.85")
    printed(deg(m.acos(low)), "32.860")
    printed(M("1.6")*low**2*m.sqrt(1-low**2), "0.61256")
    printed(low*(M(".2")+M("1.6")*low**2), "1.11633")
    printed(60*low, "50.4")
    printed(low/5, "0.168")


def sphere():
    w = 2*u*(2*u*u-1)
    eq(s.integrate(w, u), u**4-u**2)
    eq(w.diff(u), 12*u**2-2)
    f = s.Rational(1, 4)
    d = (s.sqrt(6-3*f**2)-3*f)/6
    eq(w.subs(u, d+f), w.subs(u, d))
    check(0 < d < 1/s.sqrt(6) < d+f < 1/s.sqrt(2) < 1-f, "weights")
    h = m.findroot(lambda v: 4*((v+.25)**3-v**3)-.5, .3)
    printed(h, "0.27682")
    printed(h+.25, "0.52682")
    # 실제 구면 극각으로 반사력과 흡수력을 따로 적분
    for lo, hi, literal in [(0, 1, None), (.75, 1, "1.246094"), (h, h+.25, "0.870246")]:
        angles = [m.acos(hi), m.acos(lo)]
        val = 1-(hi**2-lo**2)+m.quad(lambda i: 4*m.sin(i)*m.cos(i)**3, angles)
        if literal:
            printed(val, literal)
        else:
            close(val, 1)


def coax():
    I, R1, R2, V0, D = s.symbols("I R1 R2 V0 D", positive=True)
    R = R1+R2
    V = V0-I*R*z
    h = s.log(r/a)/D
    potential = (1-h)*(V0-I*R1*z)+h*I*R2*z
    Er, Ez = -potential.diff(r), -potential.diff(z)
    eq(Er, V/(r*D))
    eq(Ez, I*(R1-R*h))
    eq((r*Er).diff(r)/r+Ez.diff(z))
    Sr, Sz = -I*Ez/(2*s.pi*r), I*Er/(2*s.pi*r)
    eq((r*Sr).diff(r)/r+Sz.diff(z))
    eq((-2*s.pi*r*Sr).subs(r, a), I**2*R1)
    eq((2*s.pi*r*Sr).subs(r, a*s.exp(D)), I**2*R2)
    power = s.integrate(2*s.pi*r*Sz, (r, a, a*s.exp(D)))
    eq(power, I*V)
    eq(-power.diff(z), I**2*R)
    invariant = V*(h-R1/R)
    eq(invariant.diff(z)+invariant.diff(r)*Sr/Sz)
    # 출구 양 모서리에서 흐름선 역추적
    H = m.odefun(lambda w, v: (2-3*v)/(3+3*w), 0, M(0))
    G = m.odefun(lambda w, v: (2-3*v)/(3+3*w), 0, M(1))
    close(H(3), M(".5"))
    close(G(3), M(".75"))
    for val, literal in zip([24*H(3), 24*(1-G(3)), 24*(G(3)-H(3))], ["12", "6", "6"]):
        printed(val, literal)


def waves():
    # 무차원 위상 z=kz, t=omega*t
    A, B = s.cos(z-t), r*s.cos(z+t)
    flux = 2*(A+B)*(A-B)
    density = (A+B)**2+(A-B)**2
    eq(density.diff(t)+flux.diff(z))
    eq(s.integrate(flux.expand(), (t, 0, 2*s.pi)), 2*s.pi*(1-r**2))
    eq(s.integrate(density.expand(), (t, 0, 2*s.pi)), 2*s.pi*(1+r**2))
    c1, c2 = (1-r**2)*s.cos(2*z), (1+r**2)*s.sin(2*z)
    eq(c1*c1+c2*c2, (1-r**2)**2+4*r*r*s.sin(2*z)**2)
    for rho in [M(".5"), M(".19"), M(".87")]:
        def S(v):
            return 2*(m.cos(m.pi/4-v)**2-rho**2*m.cos(m.pi/4+v)**2)
        center = 3*m.pi/4
        width = m.findroot(lambda v: S(center+v), (.05, .8))
        f = 2*width/m.pi
        q = -m.quad(S, [center-width, center+width])/m.pi
        close(f, 2*m.atan(rho)/m.pi)
        close(q, 2*rho/m.pi-(1-rho**2)*f)
        if rho == M(".5"):
            printed(f, "0.29517")
            printed(q, "0.096934")
            printed((1-rho**2)/(1+rho**2), "0.600")


def shell():
    # 시간 t의 단위는 tau, 면전류 j의 단위는 J이다.
    j1, j2 = s.exp(-t)-1, (s.exp(-x)-1)*s.exp(x-t)
    eq(j1.diff(t)+j1, -1)
    eq(j2.diff(t)+j2)
    eq(j1.subs(t, 0))
    eq(j1.subs(t, x), j2.subs(t, x))
    C, D, K, j, dK, Rs = s.symbols("C D K j dK Rs")
    tau = C/(2*s.pi*a*Rs)
    dX = -j/tau
    heat = 2*s.pi*a*Rs*j**2
    eq(-2*s.pi*a*Rs*j*(K-(K+j)), heat)
    eq(K*(C*dX+D*dK)-(C*(K+j)*dX+D*K*dK), heat)
    Q1 = s.integrate(j1**2, (t, 0, x))
    Q2 = s.integrate(j2**2, (t, x, s.oo))
    eq(Q1+Q2, x-1+s.exp(-x))
    eq(Q2, (1-s.exp(-x))**2/2)
    eq(s.limit((Q1+Q2)/x**2, x, 0), s.Rational(1, 2))
    eq(s.limit(Q2/(Q1+Q2), x, 0), 1)
    first = m.quad(lambda v: (1-m.exp(-v))**2, [0, 1])
    tail = m.quad(lambda v: ((1-1/m.e)*m.exp(-v))**2, [0, m.inf])
    printed(M("4e-7")*m.pi**2*M(".02")**2*10**9*(first+tail), "0.58093")
    printed(tail/(first+tail), "0.54308")


def grin():
    # a = tan(alpha)
    U = a*s.sin(g*x)
    eq(U.diff(x, 2)+g*g*U)
    eq(U.diff(x)**2, g*g*(a*a-U*U))
    Y = s.asinh(U)/g
    index = n/s.cosh(g*y)
    eq(Y.diff(x, 2), (index*index.diff(y)).subs(y, Y)*(1+a*a)/n**2)
    eq(index.subs(y, Y)**2, n*n*(1+Y.diff(x)**2)/(1+a*a))
    eq(s.integrate(1/(1+(1+a*a)*u*u), (u, 0, s.oo)), s.pi/(2*s.sqrt(1+a*a)))
    for angle in (5, 30, 44):
        v = m.tan(rad(angle))
        def path(X):
            return m.asinh(v*m.sin(20*X))/20
        end = m.findroot(path, .16)
        length = m.quad(lambda X: 1.5*m.sech(20*path(X))*m.sqrt(1+m.diff(path, X)**2), [0, end])
        close(length, 1.5*m.pi/20)
        if angle == 30:
            printed(path(end/2)*100, "2.7465")
            printed(end*100, "15.708")
            printed(length/M("3e8")*10**9, "0.78540")
    printed(deg(m.findroot(lambda v: m.asinh(m.tan(v))-M(".6"), .5)), "32.483")


def prism():
    # x는 외부 입사각
    A = s.pi/3
    q = s.sin(A)*s.sqrt(n*n-s.sin(x)**2)-s.cos(A)*s.sin(x)
    eq(q, s.expand_trig(n*s.sin(A-s.asin(s.sin(x)/n))))
    eq(q.diff(x), -s.cos(x)*(s.cos(A)+s.sin(A)*s.sin(x)/s.sqrt(n*n-s.sin(x)**2)))
    def snell(k, i):
        return k*m.sin(m.pi/3-m.asin(m.sin(i)/k))
    red = M("1.50")
    angles = []
    for k, literal in [(red, "27.92049"), (M("1.54"), "30.94724")]:
        angle = m.findroot(lambda v: snell(k, v)-1, .5)
        close(angle, m.asin(m.sqrt(k*k-1)*m.sin(m.pi/3)-.5))
        printed(deg(angle), literal)
        angles.append(angle)
    low, high = angles
    center = (low+high)/2
    printed(deg(center), "29.43386")
    printed(deg(high-center), "1.51337")
    for j, literal in [(1, "75.8022"), (-1, "83.6074")]:
        i = center+rad(j)
        check(snell(red, i) < 1 < snell(M("1.54"), i), "separation")
        printed(deg(m.asin(snell(red, i))), literal)
    factor = m.sqrt(-2*m.diff(lambda v: snell(red, v), low))
    printed(factor, "1.17749")
    h = M("1e-18")
    close(m.acos(snell(red, low+h))/m.sqrt(h), factor, "1e-16")


def rainbow():
    ref = s.asin(s.sin(x)/n)
    eq(ref.diff(x), s.cos(x)/s.sqrt(n*n-s.sin(x)**2))
    eq(ref.diff(x, 2), -(n*n-1)*s.sin(x)/(n*n-s.sin(x)**2)**s.Rational(3, 2))
    eq(ref.diff(n), -s.tan(ref)/n)
    eq(9*(1-u)-(n**2-u), 9-n**2-8*u)
    eq((s.sin(x)**2).diff(x), s.sin(2*x))
    def angle(k, i):
        return m.pi+2*i-6*m.asin(m.sin(i)/k)
    def stationary(k):
        return m.findroot(lambda v: m.diff(lambda i: angle(k, i), v), 1.25)
    k = M(4)/3
    i0 = stationary(k)
    close(m.sin(i0)**2, (9-k*k)/8)
    refr = m.asin(m.sin(i0)/k)
    check(refr < m.asin(1/k), "partial reflection")
    check(deg(angle(M("1.32"), stationary(M("1.32"))))+180 > 220, "angle branch")
    curve = lambda v: angle(k, v)
    K = m.diff(curve, i0, 2)
    close(K, 6*(k*k-1)*m.sin(i0)/(k*k-m.sin(i0)**2)**M("1.5"))
    slope = m.diff(lambda v: angle(v, m.asin(m.sqrt((9-v*v)/8))), k)
    close(slope, 6*m.tan(refr)/k)
    for val, literal in [(deg(i0), "71.832"), (deg(refr), "45.448"),
                         (deg(curve(i0)), "50.978"), (K, "5.41733"),
                         (deg(slope)/100, "2.619")]:
        printed(val, literal)
    for delta in (M("1e-4"), M("1e-12")):
        h = m.sqrt(2*delta/K)
        estimate = 2*m.sin(2*i0)*h
        lo, hi = [m.findroot(lambda v: curve(v)-curve(i0)-delta,
                             (i0+j*h, i0+j*2*h)) for j in [-1, 1]]
        exact = m.sin(hi)**2-m.sin(lo)**2
        check(abs(exact/estimate-1) < 2*delta, "caustic asymptote")
        if delta == M("1e-4"):
            printed(estimate, "0.0072004")


def fiber():
    # 원 위 충돌점 (x,y), 입사 방향 (a,0,b)
    vx, vy = a-2*a*x*x, -2*a*x*y
    eq(x*vy-y*vx, -a*y)
    eq((vx**2+vy**2-a*a).expand().subs(y**2, 1-x*x))
    eq(n**2*(1-(u/n)**2*(1-y*y))-p*p, n*n-p*p-u*u*(1-y*y))
    # h=cos(t), 두 활꼴 면적
    eq(4*s.integrate(s.sin(x)**2, (x, 0, t)), 2*(t-s.sin(t)*s.cos(t)))
    n1, n2 = M("1.50"), M("1.48")
    N2 = n1*n1-n2*n2
    printed(N2, "0.0596")
    beta = m.asin(m.sin(rad(30))/n1)
    h = m.findroot(lambda v: n1*m.sin(m.acos(m.sin(beta)*m.sqrt(1-v*v)))-n2, .9)
    printed(h, "0.872697")
    frac = 4/m.pi*m.quad(lambda v: m.sqrt(1-v*v), [h, 1])
    close(frac, 2/m.pi*(m.acos(h)-h*m.sqrt(1-h*h)))
    printed(frac, "0.053471")
    printed(n1*12/(M("3e8")*m.cos(beta))*10**9, "63.640")


def fermat():
    Y = p*s.cosh(x/p)
    eq(Y.diff(x, 2), Y/p**2)
    eq(Y**2, p**2*(1+Y.diff(x)**2))
    A = s.acosh(2/p)
    D = 2*p*A
    eq(D.diff(p), 2*A-4/s.sqrt(4-p*p))
    B = p*z+2*s.sqrt(4-p*p)-p*p*A
    eq(B.diff(p), z-D)
    eq(B.subs(z, D), 2*s.sqrt(4-p*p)+p*p*A)
    eq((p**2*(s.sinh(t)*s.cosh(t)-t)).diff(t), 2*p**2*s.sinh(t)**2)
    # 각 내부 경로는 끝점 조건으로 풀고 실제 선요소 적분과 하한 적분 비교
    ell = M("2.640")
    width = lambda v: 2*v*m.acosh(2/v)
    printed(width(1), "2.633916")
    printed(width(M("1.1")), "2.650937")
    roots = [m.findroot(lambda v: v*m.cosh(ell/(2*v))-2, pair, solver="bisect",
                        maxsteps=160) for pair in [(1, 1.1), (1.1, 2)]]
    values = []
    for v, lp, lj in [(M(1), "1", "4.787144"), (roots[0], "1.02080175", "4.787205"),
                      (roots[1], "1.18826091", "4.785979")]:
        path = lambda X: v*m.cosh(X/v)
        J = 2*m.quad(lambda X: path(X)*m.sqrt(1+m.diff(path, X)**2), [0, width(v)/2])
        J += v*(ell-width(v))
        close(J, v*ell+2*m.quad(lambda Y: m.sqrt(Y*Y-v*v), [v, 2]))
        close(J, v*ell+2*m.sqrt(4-v*v)-v*v*m.acosh(2/v))
        printed(v, lp)
        printed(J, lj)
        values.append(J)
    check(values[2] < values[0] < values[1], "global minimum")


if __name__ == "__main__":
    for unit in [5, 6]:
        tex_check(unit)
    print(f"TeX structure PASS ({count} checks)")
    tests = [sail, sphere, coax, waves, shell, grin, prism, rainbow, fiber, fermat]
    for idx, test in enumerate(tests):
        current = f"{5+idx//5}.{1+idx%5}"
        start = count
        test()
        print(f"{current} {test.__name__}: PASS ({count-start} checks)")
    print(f"10/10 PASS, {count} checks including TeX")
