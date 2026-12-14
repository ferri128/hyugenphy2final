"""단원 3, 4 보너스 B 검산. Python 3, SymPy 및 mpmath. 파일을 쓰지 않는다."""
from pathlib import Path
import re
import sympy as sp
import mpmath as mp

mp.mp.dps = 35
M, pi, sq = mp.mpf, mp.pi, mp.sqrt
i, diff = sp.I, sp.diff
count = 0
root = Path(__file__).resolve().parents[1] / "tex"


def check(ok, detail):
    global count
    if not ok:
        raise AssertionError(detail)
    count += 1


def zero(*exprs):
    """기호식의 잔차를 정확히 소거한다."""
    for expr in exprs:
        residual = sp.simplify(expr)
        check(residual == 0, (expr, residual))


def near(actual, expected, tol="1e-24"):
    check(abs(actual - expected) <= M(tol) * max(1, abs(expected)),
          (actual, expected))


def printed(actual, decimal):
    """해설에 표시한 단위에서 마지막 자리의 반 단위까지 허용한다."""
    half = M("0.5") / 10 ** len(decimal.partition(".")[2])
    check(abs(actual - M(decimal)) <= half + M("1e-25"), (actual, decimal))


def u36():
    x, r, q, h, k = sp.symbols("x r q h k", positive=True)
    z, y = i*x*r, 2*i*x/r
    T = sp.Matrix([[1, z], [0, 1]])
    cell = T * sp.Matrix([[1, 0], [y, 1]]) * T
    zero(cell.det()-1, cell.trace()-2*(1-2*x**2),
         cell[0, 1]/y-r**2*(1-x**2),
         1-2*sp.sin(q/2)**2-sp.cos(q),
         2*diff(sp.sin(q/2), q)-sp.cos(q/2))
    # h=exp(-kappa/2), k=C_s/C. 해가 행렬의 두 행과 끝단 전류 조건을 만족한다.
    v = sp.Matrix([i*r*(1/h-h)/2, 1])
    zero(*(cell.subs(x, (h+1/h)/2)*v + v/h**2))
    xs2 = (1+sp.sqrt(1+k**-2))/2
    zero(4*k**2*xs2*(xs2-1)-1)
    L, C, d = M("1e-4"), M("1e-8"), M(".05")
    wc = 2/sq(L*C)

    def network(w):
        coil = 1j*w*L/2
        T = mp.matrix([[1, coil], [0, 1]])
        return T*mp.matrix([[1, 0], [1j*w*C, 1]])*T

    def phase(w):
        return mp.acos(network(w)[0, 0].real)

    w = wc*M(".6")
    Z = (mp.exp(1j*phase(w))-network(w)[0, 0])/network(w)[1, 0]
    near(Z, 80)
    near(d/mp.diff(phase, w), 40000)
    ws = mp.findroot(lambda w: network(w)[0, 0].real+M("2.125"), wc)
    grid = network(ws)
    Zs = (-4-grid[0, 0])/grid[1, 0]
    Cs = -1/(1j*ws*Zs)
    near(ws, 2500000)
    near(Cs/C, M(8)/15)
    printed(Cs.real*1e9, "5.33")
    near(1/(1j*ws*L/2+1/(1j*ws*C+1/(1j*ws*L/2+Zs))), 1/Zs)


def u37():
    a, b, d, v, h, u, mu, I, flux = sp.symbols("a b d v h u mu I flux", positive=True)
    D = sp.cosh(u)-sp.cos(v)
    scale = h/D
    field = mu*I/(2*sp.pi*scale)
    nx = diff(h*sp.sinh(u)/D, u)/scale
    L = mu/(2*sp.pi)*sp.acosh((a*a+b*b-d*d)/(2*a*b))
    zero(nx-(1-sp.cosh(u)*sp.cos(v))/D,
         field**2*scale**2/(2*mu)-mu*I**2/(8*sp.pi**2),
         sp.integrate(-field**2*nx*scale/(2*mu), (v, 0, 2*sp.pi))+mu*I**2/(4*sp.pi*h),
         diff(L, d)**2-(mu*d/(2*sp.pi))**2/(((a*a+b*b-d*d)/2)**2-a*a*b*b),
         -diff(flux**2/(2*L), d)-flux**2*diff(L, d)/(2*L**2))
    a, b, d, mu = M(".01"), M(".05"), M(".03"), 4*pi*M("1e-7")
    h = mp.findroot(lambda z: sq(z*z+b*b)-sq(z*z+a*a)-d, (0, d))
    ua, ub = mp.asinh(h/a), mp.asinh(h/b)
    L = mu*(ua-ub)/(2*pi)
    flux = 1000*mu*mp.log(b/a)/(2*pi)
    I = flux/L
    # 표면 압력 적분과 자속 고정 시 에너지 변화율을 독립적으로 계산한다.
    def force(v):
        D = mp.cosh(ua)-mp.cos(v)
        B = mu*I*D/(2*pi*h)
        return -B**2/(2*mu)*(1-mp.cosh(ua)*mp.cos(v))*h/D**2

    f = mp.quad(force, [0, 2*pi])

    def energy(x):
        return pi*flux**2/(mu*mp.acosh((a*a+b*b-x*x)/(2*a*b)))

    near(f, -mp.diff(energy, d))
    near(energy(d)-energy(0), flux*(I-1000)/2)
    printed(L*1e6, "0.22465")
    printed(I/1000, "1.433")
    printed(f, "-8.960")
    printed(energy(d)-energy(0), "0.06967")


def u38():
    x, r, u, S = sp.symbols("x r u S", positive=True)
    yl, yc = 1/(i*x), i*x
    H = (1-i*x)/(1+i*x)
    zero((yl+yc+2)*H-yl+yc, yl+yc-(yl-yc)*H-2,
         H*sp.conjugate(H)-1, (r*u-u/r)/(1+u**2)-(r-1/r)/(u+1/u))
    m = sp.sqrt(2*S)
    R = (m+sp.sqrt(m*m+4))/2
    zero(R-1/R-m, m/2*m/S-1)
    # 전압 전달함수의 복소 위상에서 직접 최적 비를 역산한다.
    def phase(r, u):
        def transfer(x):
            return (1/(1j*x)-1j*x)/(1/(1j*x)+1j*x+2)
        return mp.arg(transfer(u/r)/transfer(r*u))

    r = mp.findroot(lambda r: phase(r, 1)+phase(r, 4)-pi, 3)
    err = phase(r, 1)-pi/2
    near(pi/2-phase(r, M(".25")), err)
    near(r-1/r, sq(M("8.5")))
    check(all(abs(phase(r, mp.power(4, M(j)/100))-pi/2) <= err+M("1e-30")
              for j in range(-100, 101)), "위상차 구간")
    printed(mp.degrees(err), "21.10")
    for tau, l, c in [(r/10000, "32.26", "3.226"), (1/(10000*r), "3.100", "0.3100")]:
        printed(tau*100*1000, l)
        printed(tau/100*1e6, c)


def u39():
    a, eta, k, s, b, y, B = sp.symbols("a eta k s b y B", real=True)
    f = lambda z: k*(a*z+eta*z**3)
    c0 = k*(a*b+eta*(b**3+3*b*s**2/2))
    c1 = -k*s*(a+3*eta*b*b+3*eta*s*s/4)
    c2, c3 = 3*k*eta*b*s*s/2, -k*eta*s**3/4
    zero(f(b-s*y)-c0-c1*y-c2*(2*y*y-1)-c3*(4*y**3-3*y),
         -4*c3/(k*s**3)-eta, -s*c2/(6*c3)-b,
         -c1/(k*s)-3*eta*(b*b+s*s/4)-a,
         diff(a*B**2/2+eta*B**4/4, B)-f(B)/k)
    N, area, length = 100, M("1e-4"), M(".5")
    s, k = 10/(N*area*1000), length/N
    a, eta, b = mp.findroot(lambda a, e, b: (
        -k*s*(a+3*e*b*b+3*e*s*s/4)+2, 3*k*e*b*s*s/2-M(".75"),
        -k*e*s**3/4+M(".25")), (80, 180, M(".4")))
    near(a, 100)
    near(eta, 200)
    Bi = b-s*mp.cos(pi)
    near(Bi, M("1.5"))
    current = lambda u: k*(a*(b-s*mp.cos(u))+eta*(b-s*mp.cos(u))**3)
    for n, expected in enumerate(["1.125", "-2", ".75", "-.25"]):
        near(mp.quad(lambda u: current(u)*mp.cos(n*u), [0, 2*pi]) /
             (pi if n else 2*pi), M(expected))
    near(current(pi), M("4.125"))
    W = area*length*mp.quad(lambda z: a*z+eta*z**3, [0, Bi])
    printed(W*1000, "18.28")


def u310():
    x, y, a, b, A, G, sig, h = sp.symbols("x y a b A G sig h", positive=True)
    p, q = a**-2, b**-2
    F = 1-p*x*x-q*y*y
    D0, D1 = 2*(p+q), 2*(3*p+q)
    psi = -sig*F*(A/D0+G*x/D1)
    zero(diff(psi, x, 2)+diff(psi, y, 2)-sig*(A+G*x),
         psi.subs(y, b*sp.sqrt(1-p*x*x)))
    for sign in (1, -1):
        X = (-1+sign*sp.sqrt(1+3*h*h))/(3*h)
        zero(h-2*X-3*h*X**2)
    a, b, A, G, sig, t = M(".1"), M(".05"), 2, 56, 58000000, M(".001")
    D0, D1 = 2*(a**-2+b**-2), 2*(3*a**-2+b**-2)
    near(A*D1/(a*D0), 28)
    gx = lambda x, y: 2*x/a**2*(A/D0+G*x/D1)-(1-(x/a)**2-(y/b)**2)*G/D1
    gy = lambda x, y: 2*y/b**2*(A/D0+G*x/D1)
    for start, ans in [(a, "4.343"), (-a, "-7.676")]:
        xc = mp.findroot(lambda x: gx(x, 0), (start, start/2))
        printed(100*xc, ans)
    # 전류 밀도 제곱의 직접 적분. 각도 의존성이 4차 이하라 등간격 12점으로 정확하다.
    def integrand(r):
        pts = [(a*r*mp.cos(j*pi/6), b*r*mp.sin(j*pi/6)) for j in range(12)]
        return a*b*r*pi/6*sum(gx(x, y)**2+gy(x, y)**2 for x, y in pts)
    heat = t*sig*mp.quad(integrand, [0, 1])
    near(heat, pi*a*b*t*sig*(A*A/(2*D0)+G*G*a*a/(12*D1)))
    printed(heat, "3.523")


def u46():
    r, k, d, w, v = sp.symbols("r k d w v", positive=True)
    J0, J1 = sp.besselj(0, k*r), sp.besselj(1, k*r)
    zero(diff(r*diff(J0, r), r)+k*k*r*J0,
         diff(r**2*(J0**2+J1**2)/2, r)-r*J0**2)
    f, g = sp.Function("f")(r), sp.Function("g")(r)
    zero(f*diff(r*diff(g, r), r)-g*diff(r*diff(f, r), r)
         -diff(r*(f*diff(g, r)-g*diff(f, r)), r),
         diff((w+d*v)**2*(1+d*r), d).subs(d, 0)-2*w*v-r*w**2)
    chi = mp.besseljzero(0, 1)
    f0 = chi*300000000/(2*pi*M(".1"))
    printed(f0/1e9, "1.14822")
    weight = lambda z: z*mp.besselj(0, chi*z)**2
    norm = mp.quad(weight, [0, 1])
    near(norm, mp.besselj(1, chi)**2/2)
    # 분리한 각 영역에서 정칙해와 벽을 만족하는 해의 접합 행렬식
    def eigenval(interface, core, delta):
        def det(k):
            l = k*sq(1+delta) if core else k
            h = k if core else k*sq(1+delta)
            left = lambda z: mp.besselj(0, l*z)
            right = lambda z: (mp.besselj(0, h*z)*mp.bessely(0, h)
                               -mp.bessely(0, h*z)*mp.besselj(0, h))
            return (left(interface)*mp.diff(right, interface)
                    -right(interface)*mp.diff(left, interface))
        return mp.findroot(det, chi)

    for core, z, ans, shift, unit in [
            (True, M(".5"), "0.647195", "-7.431", 1000000),
            (False, sq(3)/2, "0.00907160", "-104.2", 1000)]:
        ratio = mp.quad(weight, [0, z] if core else [z, 1])/norm
        printed(ratio, ans)
        printed(-ratio*f0/100/unit, shift)
        step = M("1e-7")
        slope = (eigenval(z, core, step)-eigenval(z, core, -step))/(2*step)
        near(slope/chi, -ratio/2, "1e-13")


def u47():
    r, c, t, th = sp.symbols("r c t th", positive=True)
    u = t-r/c
    p = sp.Function("p")(u)
    v, a = diff(p, t), diff(p, t, 2)
    # E  단위 1/(4 pi epsilon0), B 단위 mu0/(4 pi)
    Br = sp.sin(th)*(v/r**2+a/(c*r))
    Er = 2*sp.cos(th)*(p/r**3+v/(c*r**2))
    Et = sp.sin(th)*(p/r**3+v/(c*r**2)+a/(c**2*r))
    zero(diff(Er, t)-diff(sp.sin(th)*Br, th)/(r*sp.sin(th)),
         diff(Et, t)+diff(r*Br, r)/r,
         (diff(r*Et, r)-diff(Er, th))/r+diff(Br, t)/c**2,
         sp.integrate(sp.sin(th)**3, (th, 0, sp.pi))-sp.Rational(4, 3))
    W = ((p+r*v/c)**2+(r*v/c)**2)/(2*r**3)
    zero(r*r*Et*Br/sp.sin(th)**2-diff(W, t)-a**2/c**3)
    c, T, p0, eps = 300000000, M("1e-9"), M("1e-12"), M("8.854e-12")
    r, K = c*T/pi, 1/(6*pi*eps)

    def power(x):
        p = p0*mp.sin(pi*x)**2
        v = pi*p0/T*mp.sin(2*pi*x)
        a = 2*pi*pi*p0/T**2*mp.cos(2*pi*x)
        return K*T*r*r*(p/r**3+v/(c*r*r)+a/(c*c*r))*(v/r**2+a/(c*r))

    mid = mp.quad(power, [0, M(".5")])
    total = mp.quad(power, [0, 1])
    near(mid/total, M(".5")+1/(4*pi))
    near(total*(c*T)**3/(K*p0**2), 2*pi**4)
    printed(total*1e12, "43.23")
    printed(mid*1e12, "25.06")


def u48():
    x, y, z, u, v, w, b = sp.symbols("x y z u v w b", real=True)
    E, F = sp.Matrix([x, y, z]), sp.Matrix([u, v, w])
    gamma = 1/sp.sqrt(1-b*b)
    # 축을 부스트와 나란히 선택한다. 종방향 성분도 임의로 둔다.
    Ep = sp.Matrix([gamma*(x-b*v), gamma*(y+b*u), z])
    Fp = sp.Matrix([gamma*(u+b*y), gamma*(v-b*x), w])
    A, B = E.dot(E)-F.dot(F), E.dot(F)
    S, P = E.dot(E)+F.dot(F), E.cross(F)
    zero(Ep.dot(Ep)-Fp.dot(Fp)-A, Ep.dot(Fp)-B,
         S**2-A**2-4*B**2-4*P.dot(P),
         (1-b*b)*Ep.cross(Fp)[2]-(1+b*b)*P[2]+b*(S-z*z-w*w))
    s, p = sp.symbols("s p", positive=True)
    bs = 2*p/(s+sp.sqrt(s*s-4*p*p))
    zero((1+bs**2)*p-bs*s)
    energy = lambda t: ((5-4*t)**2+(3*t)**2+9+(4-5*t)**2)/(2*(1-t*t))
    t = mp.findroot(lambda z: mp.diff(energy, z), M(".4"))
    near(t, M(".5"))
    near((5-4*t)/sq(1-t*t), 2*sq(3))
    near(3*t/sq(1-t*t), sq(3))
    near(4-5*t, 3*t)
    printed(energy(t)*M(".08854"), "1.3281")
    # 평행한 장에 대해 임의 방향의 추가 부스트
    second = (Ep.dot(Ep)+Fp.dot(Fp)).subs({u: x, v: y, w: z})
    zero(second-2*z*z-2*(1+b*b)*(x*x+y*y)/(1-b*b))


def u49():
    n, m, g, x, y, a, b, h = sp.symbols("n m g x y a b h", positive=True)
    N = n+m
    E = 2*(n*a+m*b)/(N+g)
    zero(n*(2*a-E)-m*(E-2*b)-g*E,
         n*a*a+m*b*b-n*(E-a)**2-m*(E-b)**2-g*E**2,
         1/N-4*g/(N+g)**2-(N-g)**2/(N*(N+g)**2))
    lam = (N+sp.sqrt((n-m)**2+4*h**2))/2
    zero((lam-n)*(lam-m)-h*h,
         lam*(x*x+y*y)-(n*x*x+m*y*y+2*h*x*y)-((lam-n)*x-h*y)**2/(lam-n))

    def absorb(ratio, phase, g):
        b = ratio*mp.exp(1j*phase)
        # 두 출사 진폭을 연립해서 구한 후 전력 차를 사용
        left, right = mp.lu_solve([[1, -1], [1+g, 4]], [b-1, 1+4*b-g])
        return 1-(abs(left)**2+4*abs(right)**2)/(1+4*ratio**2)

    worst = lambda r, g: absorb(r, pi/3, g)
    r, g = mp.findroot(lambda r, g: (mp.diff(lambda x: worst(x, g), r),
                                      mp.diff(lambda y: worst(r, y), g)), (1.6, 5))
    near(g, 5)
    near(377/g, M("75.4"))
    near(r, (3+sq(13))/4)
    near(worst(r, g), (5+sq(13))/10)
    near(worst(1, g), M(".84"))
    near(absorb(1, 0, g), 1)
    printed(r, "1.6514")
    printed(worst(r, g), "0.86056")
    check(all(absorb(r, pi*j/60, g) >= worst(r, g)-M("1e-30")
              for j in range(-20, 21)), "위상 오차 범위")


def u410():
    w, o, c, d, p, q = sp.symbols("w o c d p q", positive=True)
    t = {}
    phase = {}
    for s in (1, -1):
        k = sp.sqrt(w**2-w*p/(w-s*o))/c
        phase[s] = w/c-p/(2*c*(w-s*o))
        t[s] = d*p/(2*c*(w-s*o)**2)
        zero(k.subs(p, 0)+p*diff(k, p).subs(p, 0)-phase[s],
             d*(diff(phase[s], w)-1/c)-t[s])
    angle = d*(phase[-1]-phase[1])/2
    zero(angle**2-o**2*t[1]*t[-1], t[1]/t[-1]-((w+o)/(w-o))**2,
         (w*(q-1)/(q+1)).subs(q, (w+o)/(w-o))-o)
    w, d, c = 2*pi*10**9, 30000, 300000000
    # 정수 단위 ns를 사용해 이진 부동소수점 변환을 피한다.
    plus, minus = M(39)/4/10**9, M(13)/12/10**9
    ratio = sq(plus/minus)
    o = w*(ratio-1)/(ratio+1)
    p = M(2)*c/d*plus*(w-o)**2
    eps, mass, e = M("8.854e-12"), M("9.109e-31"), M("1.602e-19")
    printed(1000*mass*o/e, "17.86")
    printed(p*mass*eps/e**2/10**11, "6.048")
    near(p/(w*(w-o)), M(".0000975"))
    near(o*sq(plus*minus)/pi, M(13)/4)
    # 정확한 제곱근 분산식으로부터 일차 근사 오차와 정수 모호성 확인
    exact = lambda x, s: mp.sqrt(x*x-x*p/(x-s*o))/c
    for s, delay in [(1, plus), (-1, minus)]:
        exact_delay = d*(mp.diff(lambda x: exact(x, s), w)-M(1)/c)
        near(exact_delay/delay, 1, ".0001")
    full = (exact(w, -1)-exact(w, 1))*d/2
    near(full/pi, M(13)/4, ".0002")
    check(mp.nint(full/pi-M(".25")) == 3, full)


def structure():
    """문제와 해설의 대응 관계, 항목, 금지 문자열 및 환경을 검사한다."""
    for u in (3, 4):
        titles = {}
        for kind, folder, name in [("prob", "problems", "문항"), ("sol", "solutions", "해설")]:
            path = root / folder / f"{kind}0{u}b.tex"
            src = path.read_text(encoding="utf-8")
            check(src.splitlines()[0] == r"\section*{심화 보너스 " + name + " (Set B)}", path)
            check(not re.search(r"\\(?:unit\b|documentclass|begin\{document\}|usepackage|"
                                r"newcommand|definecolor)|\$\$|[★☆×→≤≥°Ωμπθλε]", src), path)
            stack = []
            for action, env in re.findall(r"\\(begin|end)\{([^}]+)\}", src):
                if action == "begin":
                    stack.append(env)
                else:
                    check(stack and stack.pop() == env, (path, env))
            check(not stack and src.count(r"\[") == src.count(r"\]"), path)
            depth = 0
            for ch in re.sub(r"\\[{}]", "", src):
                depth += (ch == "{") - (ch == "}")
                if depth < 0:
                    raise AssertionError(path)
            check(depth == 0 and src.count("$") % 2 == 0, path)
            blocks = src.split(r"\begin{hard" + kind + "}")[1:]
            check(len(blocks) == 5, path)
            for j, block in enumerate(blocks, 6):
                header = re.findall(r"\{([^{}]+)\}", block.splitlines()[0])
                if kind == "prob":
                    titles[j] = header[1]
                fields = [f"{u}.{j}", titles[j]]
                if kind == "prob":
                    fields.append("난이도 5/5")
                fields.append(f"{u}-{j}")
                check(header == fields, header)
                check(re.findall(r"\(([abc])\)", block)[:3] == list("abc"), header)
                if kind == "sol":
                    check(all(r"\stp{" + str(step) + "단계." in block for step in (1, 2, 3))
                          and r"\boxed{" in block and block.rstrip().endswith(
                              "\\end{caution}\n\\end{hardsol}"), header)
        check(len(set(titles.values())) == 5, titles)


if __name__ == "__main__":
    for test in (u36, u37, u38, u39, u310, u46, u47, u48, u49, u410):
        before = count
        test()
        print(f"{test.__name__[1]}.{test.__name__[2:]} PASS ({count-before} checks)", flush=True)
    print(f"10/10 PASS ({count} math checks)")
    structure()
    print("TeX structure PASS")
