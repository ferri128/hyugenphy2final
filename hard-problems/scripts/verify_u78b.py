"""단원 7, 8 Set B 검산. Python 3 + SymPy(의존 패키지 mpmath 포함).
python -B scripts/verify_u78b.py 로 실행한다. 파일은 읽기만 한다.
"""
import cmath
import math as m
import re
from pathlib import Path

import mpmath as mp
import sympy as s

Q = s.Rational
pi = m.pi
mp.mp.dps = 32
count = 0


def check(ok, detail):
    global count
    if not ok:
        raise AssertionError(detail)
    count += 1


def zero(expr):
    check(s.simplify(expr) == 0, expr)


def near(actual, expected, tol=1e-10):
    check(abs(actual - expected) <= tol, (actual, expected, tol))


def structure():
    root = Path(__file__).resolve().parents[1] / "tex"
    for unit in (7, 8):
        titles = {}
        for folder, prefix, env, word in (
            ("problems", "prob", "hardprob", "문항"),
            ("solutions", "sol", "hardsol", "해설"),
        ):
            path = root / folder / f"{prefix}0{unit}b.tex"
            src = path.read_text(encoding="utf-8")
            check(src.splitlines()[0] == r"\section*{심화 보너스 " + word + " (Set B)}", path)
            check(not re.search(r"[★☆×→≤≥°Ωμπθλε]|\$\$|\\(?:unit\b|documentclass|usepackage|newcommand|definecolor|begin\{document\})", src), path)
            stack = []
            for op, name in re.findall(r"\\(begin|end)\{([^}]+)\}", src):
                if op == "begin":
                    stack.append(name)
                else:
                    check(stack and stack.pop() == name, name)
            check(not stack and src.count(r"\[") == src.count(r"\]"), path)
            chunks = src.split(r"\begin{" + env + "}")[1:]
            check(len(chunks) == 5, path)
            for k, chunk in enumerate(chunks, 6):
                header = re.findall(r"\{([^{}]+)\}", chunk.splitlines()[0])
                number = f"{unit}.{k}"
                expected = [number, header[1]]
                if prefix == "prob":
                    expected.append("난이도 5/5")
                    titles[k] = header[1]
                    check(re.findall(r"\\textbf\{\(([a-z])\)\}", chunk) == list("abc"), number)
                else:
                    check(header[1] == titles[k], number)
                    check(all(f"({c})" in chunk for c in "abc"), number)
                    check(chunk.count(r"\stp{") >= 3 and r"\stp{1단계." in chunk, number)
                    check(r"\boxed{" in chunk and chunk.rstrip().endswith(
                        "\\end{caution}\n\\end{hardsol}"), number)
                check(header == expected + [f"{unit}-{k}"], header)
                check(chunk.count("$") % 2 == 0 and chunk.count("{") == chunk.count("}"), number)


def u76():
    a, b = s.symbols("a b", real=True)
    zero(s.sin(a+b) + s.sin(a-b) - 2*s.sin(a)*s.cos(b))
    zero(s.sin(a+b) - s.sin(a-b) - 2*s.cos(a)*s.sin(b))
    ratio = (3-s.sqrt(5))/8
    check([k for k in (1, 2) if s.simplify(s.cos(k*s.pi/5)**2-ratio) == 0] == [2], "f")
    # 두 셀의 실제 구간별 투과율을 직접 적분한다.
    f = mp.mpf(2)/5
    phase = mp.exp(2j*mp.pi/3)

    def field(order, widths):
        ans = 0j
        for n, width in enumerate(widths):
            edge = [n-.5, n-width/2, n+width/2, n+.5]
            for l, r, trans in zip(edge, edge[1:], (1, phase, 1)):
                ans += trans * mp.quad(lambda x: mp.exp(-2j*mp.pi*order*x), [l, r])
        return ans/len(widths)

    c = [field(k, [f, f]) for k in range(6)]
    near(abs(c[0])**2, 7/25)
    near(abs(c[0]+1j)**2, (32+10*m.sqrt(3))/25)
    near(abs(c[2]/c[1])**2, float(ratio))
    near(2*abs(c[1])**2, .54988, 5e-6)
    check(min(map(abs, c[1:5])) > .01, c)
    near(c[5], 0)
    eps = mp.mpf("0.01")
    for widths, half, fifth in [([f+eps, f-eps], .0001963364, 0),
                                ([f+eps]*2, 0, .000297540702)]:
        near(abs(field(.5, widths))**2, half, 1e-12)
        near(abs(field(5, widths))**2, fifth, 1e-12)
    near(2/pi*m.asin(pi*m.sqrt(.0001963364)/(2*m.sqrt(3)*m.cos(pi/5))), .01, 2e-10)
    near(.5*500e-9/20e-6, .0125)
    near(5*500e-9/20e-6, .125)


def u77():
    u = s.symbols("u", positive=True)
    v = -s.sin(u)*s.cos(2*u)/u
    F = s.cot(u)-1/u-2*s.tan(2*u)
    zero(s.trigsimp(s.diff(v, u)-v*F))
    zero(s.diff(F, u) + 1/s.sin(u)**2 - 1/u**2 + 4/s.cos(2*u)**2)
    d = 1/(2*(5/6))
    w = float(mp.findroot(lambda y: mp.sinc(mp.pi*y/d)-2/mp.pi, .27))
    near(d, .6)
    near(w, .3)
    near(1/w, 10/3)
    bands = [(1.55, 1.85), (2.15, 2.45)]

    def coherence(x):
        return sum(mp.quad(lambda k: mp.exp(2j*mp.pi*k*x), band)
                   for band in bands)/(2*w)

    near(coherence(5/6), 0)
    near(abs(coherence(5/3)), 2/pi)
    near(coherence(2.5), 0)
    # 가시도 자체의 도함수를 수치적으로 푼다.
    vis = lambda x: -mp.sinc(mp.pi*w*x)*mp.cos(mp.pi*d*x)
    peak = mp.findroot(lambda x: mp.diff(vis, x), 1.5)
    near(peak, 1.52186, 5e-6)
    near(coherence(peak)*mp.exp(-4j*mp.pi*peak), -.665141, 5e-7)
    check(all(vis(peak) >= vis((5+10*j/1000)/6) for j in range(1001)), peak)
    centers = [k/10 for k in range(15, 26)
               if any(l+.075 <= k/10 <= r-.075 for l, r in bands)]
    check(centers == [1.7, 2.3], centers)
    for center in centers:
        near(mp.quad(lambda z: mp.cos(20*mp.pi*z), [center-.075, center+.075])/.15,
             -2/(3*pi))
    check([i for i in range(31, 50, 2) if any(l <= i/20 <= r for l, r in bands)]
          == [31, 33, 35, 37, 43, 45, 47, 49], "zero width")


def u78():
    z, t, K, H, D = s.symbols("z t K H D", positive=True)
    g = 1-3*z**2+2*z**3
    h = H*s.sqrt(g)
    y = D*z+3*K*h**2*t
    zero(s.diff(K*h**3, z) - s.diff(y, t)*s.diff(h, z))
    tc = 2*D/(9*K*H**2)
    crit = {z: Q(1, 2), t: tc}
    zero(s.diff(y, z).subs(crit))
    zero(s.diff(y, z, 2).subs(crit))
    zero(y.subs(crit) - 5*D/6)
    order = 6*s.sqrt(2*g)
    zero((s.diff(y, z)/s.diff(order, z)).subs(z, Q(1, 2)) + D*(1-t/tc)/9)
    h0 = 600e-9/3
    coeff = .0018/(3*(6*h0)**2)
    near(coeff/1e8, 4.167, .0005)
    near(coeff*(6*h0)**2, .0006)
    t0 = 2*.036/(9*coeff*72*h0**2)
    near(t0, 20/3)
    near(.018+.0018*t0, .030)
    # 무차원 시간 1+e^2. 임의의 양쪽 출발점에서 속도 도약 조건을 전개한다.
    e, a, b = s.symbols("e a b", real=True)
    Y = z + Q(2, 3)*(1+e**2)*g
    zero(s.expand(Y.subs(z, Q(1, 2)+a*e)).coeff(e, 3) - (4*a**3/3-a))
    ga, gb = [g.subs(z, Q(1, 2)+j*e) for j in (a, b)]
    speed = Q(2, 9)*(ga+gb+s.sqrt(ga*gb))
    zero(s.diff(speed, e).subs(e, 0)+(a+b)/2)
    jump = 6*s.sqrt(2)*(s.sqrt(ga)-s.sqrt(gb))
    zero(s.diff(jump, e).subs({e: 0, a: -s.sqrt(3)/2, b: s.sqrt(3)/2})-9*s.sqrt(3))
    # 등면적 조건: 초기 두께를 변수로 쓴 다가 사상의 부호 있는 면적은 0이다.
    def profile(x):
        return (1-x)*mp.sqrt(1+2*x)

    for delta in (mp.mpf(".001"), mp.mpf(".00001")):
        def position(x):
            return x+2*(1+delta)*profile(x)**2/3

        def equations(l, r):
            area = mp.quad(lambda x: (position(x)-position(l))*(-3*x/mp.sqrt(1+2*x)), [l, r])
            return position(l)-position(r), area

        offset = mp.sqrt(3*delta)/2
        l, r = mp.findroot(equations, (.5-offset, .5+offset))
        check(l < .5 < r, (l, r))
        near(6*mp.sqrt(2)*(profile(l)-profile(r))/mp.sqrt(delta), 9*mp.sqrt(3), 20*delta)


def u79():
    r, p, b, a = s.symbols("r p b a", positive=True)
    x = p*b
    den = 1+(r*x)**2-2*a*r*x
    A = (1-r**2)*(1-p)*(1+p*b**2)/den
    zero(1-A-(r**2+x**2-2*a*r*x+(1-r**2)*(1-b**2)*p)/den)
    zero(s.diff(A, r)*den**2 - 2*(1-p)*(1+p*b**2)*(a*x*(1+r**2)-(1+x**2)*r))
    q = (1-m.sqrt(1/16))/(1+m.sqrt(1/16))
    x0 = q/.8
    h = .35625*(1-q)**2/.36
    p0 = (h+m.sqrt(h*h+4*x0*x0))/2
    near(p0, 5/6)
    near((x0/p0)**2, .81)

    def ports(r1, delta):
        # 유한 개수의 경로를 직접 합산하여 닫힌식과 독립적으로 확인한다.
        z = cmath.exp(1j*delta)
        total = sum((r1*.9*p0*z)**k for k in range(140))
        T = .19*(1-r1*r1)*p0*abs(total)**2
        R = abs(r1-(1-r1*r1)*.9*p0*z*total)**2
        return T, R, 1-T-R

    peak, refl, _ = ports(.8, 0)
    near(peak, .35625)
    near(refl, 1/64)
    near(ports(.8, pi)[0]/peak, 1/16)
    fsr = 3e8/(2*.001)/1e9
    near(fsr, 150)
    width = 2*fsr/pi*m.asin((1-q)/(2*m.sqrt(q)))
    near(width, 24.939, .0005)
    near(ports(.8, pi*width/fsr)[0], peak/2)
    edge = m.acos(.8)
    rbest = float(mp.findroot(lambda z: .6*(1+z*z)-1.5625*z, .45))
    near(rbest**2, .219178, 5e-7)
    low = ports(rbest, edge)[2]
    near(low, .388216, 5e-7)
    near(ports(.75, 0)[2], .638095, 5e-7)
    check(max(ports(k/1000, edge)[2] for k in range(1001)) <= low+1e-11, low)
    check(min(ports(rbest, edge*k/100)[2] for k in range(101)) >= low-1e-11, low)


def u710():
    z, a, b, t = s.symbols("z a b t", real=True)
    zero(s.diff(z*(1-z)/(a+b*z)**2, z)*(a+b*z)**3-(a-(2*a+b)*z))
    gamma = ((9.2-6.5)+1j*(6.5-2.9))/6
    near(gamma, .45+.6j)

    def signal(angle, phase, leak):
        # 두 통계적으로 독립인 기저장의 계수로 직접 투영한다.
        x = (3, 0)
        y = (2*gamma, 2*m.sqrt(1-abs(gamma)**2))
        c, f = m.cos(angle), m.sin(angle)
        return sum(abs(c*u+f*v)**2 + leak*abs(f*u-c*v)**2
                   for u, v in zip(x, (v*cmath.exp(1j*phase) for v in y)))

    def dv(angle, leak=.1):
        phase = -cmath.phase(gamma)
        hi, lo = (signal(angle, phase+shift, leak) for shift in (0, pi))
        return (hi+lo)/2, (hi-lo)/(hi+lo)

    near(signal(pi/4, 0, 0), 9.2)
    near(signal(pi/4, pi/2, 0), 2.9)
    near(signal(pi/4, 1.234, 1), 13)
    theta = m.acos(m.sqrt(4.9/14.3))
    near(m.degrees(theta), 54.171, .0005)
    near(dv(theta)[1], .596751, 5e-7)
    check(max(dv(pi*k/2000)[1] for k in range(1001)) <= dv(theta)[1], theta)
    roots = s.solve(81*(1-t)**2-Q(121, 100)*(4+9*t)*(9+4*t), t)
    leak = min(roots)
    zero(leak-(2149-55*s.sqrt(1417))/576)
    near(float(leak), .136513, 5e-7)
    near(dv(m.acos(m.sqrt((4+9*float(leak))/(13+13*float(leak)))), float(leak))[1], .55)
    for i, value in enumerate(sorted(mp.polyroots([8.1**2+(.55*4.5)**2,
            2*.55**2*4.9*4.5-8.1**2, (.55*4.9)**2]), reverse=True)):
        angle = m.acos(m.sqrt(value))
        near(m.degrees(angle), [42.605, 64.386][i], .0005)
        near(dv(angle)[1], .55)
        if i == 0:
            near(dv(angle)[0], 7.33791, 5e-6)


def u86():
    K, M, Z, T, A, R, D = s.symbols("K M Z T A R D", positive=True)
    w, i = s.symbols("w i")
    sol = s.solve([M*w+K*i-T, Z*i-K*w], (w, i))
    zero(sol[i] - K*T/M/(Z+K**2/M))
    zero(s.diff(R/((A+R)**2+D**2), R)*((A+R)**2+D**2)**2 - (A**2+D**2-R**2))

    def direct(load, cap):
        # 두 복소 운동 방정식을 그대로 푼다.
        mat = mp.matrix([[.0002+.0002j, .02], [-.02, .5+load+1j*(2-1/(100*cap))]])
        omega, current = mp.lu_solve(mat, mp.matrix([.06, 0]))
        power = load*abs(current)**2/2
        near(.03*omega.real, .0001*abs(omega)**2+.25*abs(current)**2+power)
        return omega, current, power

    omega, current, power = direct(1.5, .01)
    near(omega, 150-50j)
    near(current, 1-1j)
    near(power, 1.5)
    near(.03*omega.real, 4.5)
    near(direct(m.sqrt(13)/2, .005)[2], 1.36249, 5e-6)
    for j in range(1, 41):
        for k in range(1, 21):
            limit = 1.36249037 if k <= 5 else 1.5
            check(direct(j/10, k*.001)[2] <= limit+1e-10, (j, k))


def u87():
    # R=1. 적분 상수로 각속도를 소거한 정확한 반지름 가속도를 미분한다.
    r, w, b = s.symbols("r w b", real=True)
    n2 = w*(w+b)
    wr = (w-b+b/r)/r**2
    accel = r*wr**2-n2/r**2+r*wr*b/r**3
    zero(accel.subs(r, 1))
    zero(s.diff(accel, r).subs(r, 1)+w**2+4*b*w+b**2)
    zero(n2-3*w*b-(w**2-2*w*b))
    wc = -2-s.sqrt(3)
    zero(wc**2+4*wc+1)
    zero(wc*(wc+1)-5-3*s.sqrt(3))
    near(1-(5+3*m.sqrt(3))/12, .150321, 5e-7)
    near(1-2*3/12, .5)
    for sign in (1, -1):
        freq = (-1+sign*m.sqrt(33))/2
        near(freq, 2.37228 if sign > 0 else -3.37228, 5e-6)
        # 시간 단위 1/Omega. 비선형 원통 운동식의 속도 포함 야코비안.
        def rhs(r, u, h, z, vz):
            bz, br = r**-3, -3*z/r**4
            gravity = 8/(r*r+z*z)**1.5
            return (u, r*h*h-r*gravity+r*h*bz,
                    (vz*br-u*bz-2*u*h)/r, vz, -z*gravity-r*h*br)

        jac = mp.matrix(5)
        state = [1, 0, freq, 0, 0]
        for j in range(5):
            left, right = state.copy(), state.copy()
            left[j] -= 1e-6
            right[j] += 1e-6
            for k, (l, h) in enumerate(zip(rhs(*left), rhs(*right))):
                jac[k, j] = (h-l)/2e-6
        eig = mp.eig(jac, left=False, right=False)
        k2, v2 = freq**2+4*freq+1, freq**2-2*freq
        near(k2, 16.11684 if sign > 0 else -1.11684, 5e-6)
        near(v2, .88316 if sign > 0 else 18.11684, 5e-6)
        for mode in (0, k2, v2):
            near(min(abs(lam**2+mode) for lam in eig), 0, 1e-7)
        if sign < 0:
            near(1e4/max(lam.real for lam in eig), 9462.5, .05)


def u88():
    x = s.symbols("x", real=True)
    S1, S2 = s.sin(s.pi*x), s.sin(2*s.pi*x)
    zero(s.integrate(S1*S2, (x, 0, 1)))
    zero(s.integrate((x-Q(1, 2))*S1*S2, (x, 0, 1))+8/(9*s.pi**2))
    near(3e8*m.sqrt(5)/.2/1e9, 3.35410, 5e-6)
    near(16*.1e3/(9*pi**2), 18.013, .0005)
    a, b, c = .1, .04, 3e8
    mu = 4*pi*1e-7
    eps = 1/(mu*c*c)
    u1 = (5*a*22e-6-5e-6)/3
    u2 = 5e-6-u1
    near(u1*1e6, 2)
    near(u2*1e6, 3)
    e1, e2 = [m.sqrt(8*u/(eps*a*a*b)) for u in (u1, u2)]
    phase = pi/3
    # 공간, 시간 표본에서 자기장과 전기장을 별도로 합성한다.
    energy = force = moment = 0
    # 위치 가중 모멘트에는 삼각함수 외에 x도 곱해지므로 촘촘히 적분한다.
    n = 512
    for k in range(8):
        t = k*pi/4
        for j in range(n):
            v = (j+.5)*pi/n
            bx_wall = (2*e1*m.sin(v)*m.sin(t)-e2*m.sin(2*v)*m.sin(t+phase))/(c*m.sqrt(5))
            df = bx_wall**2/(2*mu)*a*b/(n*8)
            force += df
            moment += df*(v/pi-.5)
            for l in range(8):
                z = (l+.5)*pi/8
                ey = bx = bz = 0
                for p, q, amp, ang in [(1, 2, e1, t), (2, 1, e2, t+phase)]:
                    ey += amp*m.sin(p*v)*m.sin(q*z)*m.cos(ang)
                    bx += q*amp*m.sin(p*v)*m.cos(q*z)*m.sin(ang)/(c*m.sqrt(5))
                    bz -= p*amp*m.cos(p*v)*m.sin(q*z)*m.sin(ang)/(c*m.sqrt(5))
                energy += (eps*ey**2+(bx**2+bz**2)/mu)*a*a*b/(2*n*8*8)
    near(energy*1e6, 5)
    near(force*1e6, 22)
    near(moment/force, 32*m.sqrt(6)/(99*pi**2))
    near(abs(e1+e2*cmath.exp(1j*(phase+pi/2)))**2/(e1**2+e2**2), 1-3*m.sqrt(2)/5)


def u89():
    x = s.symbols("x", real=True)
    Y = 50*(8-2*s.I*x)/((1+s.I*x)*(2+s.I*x)**2)
    zero(s.re(Y).expand(complex=True) - 100*(x**2-6*x+4)*(x**2+6*x+4)/((1+x*x)*(4+x*x)**2))
    zero(s.im((8-2*s.I*x)/(1+s.I*x))+10*x/(1+x*x))
    data = [-22-54j, -25]
    H = [v*(2+1j*k)**2/50 for k, v in enumerate(data, 1)]
    ratio = H[1].imag/H[0].imag
    u = m.sqrt((2-ratio)/(4*ratio-2))
    tau = u/100
    thermal = -H[0].imag*(1+u*u)/u
    mag = H[0].real-thermal/(1+u*u)
    G = 20/thermal
    near(mag*1e-6/.1**2, -.0002)
    near(G, 2)
    near(G*tau, .02)
    near(abs(data[1])*m.tan(pi/6), 14.4338, .00005)
    # 시간영역에서 열용량 방정식의 주기해를 두 직교 성분으로 풀고 다시 투영한다.
    for omega in (50, 100, 50*(3-m.sqrt(5)), 50*(3+m.sqrt(5))):
        J = 10/(2+1j*.02*omega)
        A = mp.matrix([[G, 2*omega*.02], [-2*omega*.02, G]])
        temp = mp.lu_solve(A, mp.matrix([(J**2).real, -(J**2).imag]))
        measured = 0j
        for k in range(64):
            ang = 2*pi*k/64
            current = (J*cmath.exp(1j*ang)).real
            heat = abs(J)**2/G+temp[0]*m.cos(2*ang)+temp[1]*m.sin(2*ang)
            strain = -2*current**2+10*heat
            measured += strain*cmath.exp(-2j*ang)/32
        if omega in (50, 100):
            near(measured, data[0 if omega == 50 else 1])
        else:
            near(measured.real, 0)
            check(abs(measured.imag) > .01, measured)
        if omega == 100:
            near((measured/J**2).real, 0)
    near(50*(3-m.sqrt(5)), 38.197, .0005)
    near(50*(3+m.sqrt(5)), 261.803, .0005)


def u810():
    a, b, c, d, h, k = s.symbols("a b c d h k", real=True)
    bx, dx = (h+s.I*k)*a*c, -(h+s.I*k)*b*d
    by, dy = b*c*h-s.I*a*d*k, a*d*h-s.I*b*c*k
    zero(sum(s.expand(z*s.conjugate(z)) for z in (bx, dx, by, dy))
         -(a*a+b*b)*(c*c+d*d)*(h*h+k*k))
    zero(s.re(s.conjugate(dx)*dy) + a*b*d**2*h**2 - b**2*d*c*k**2)
    roots = sorted(mp.polyroots([1, -(.01+1-.72), .01]))
    rho, phi = (m.asin(m.sqrt(v)) for v in roots)
    near(m.degrees(rho), 11.537, .0005)
    near(phi, pi/6)
    near(phi/(100*4*pi*1e-7*1e4*.2), 25/12)
    delay = m.asin(m.sqrt((.135-.03)/.21))
    near(delay, pi/4)
    plate = mp.diag([cmath.exp(1j*delay), cmath.exp(-1j*delay)])

    def rot(u):
        return mp.matrix([[m.cos(u), -m.sin(u)], [m.sin(u), m.cos(u)]])

    dark = []
    for sign in (1, -1):
        e = mp.matrix([1, 0])
        p = plate*rot(sign*phi+rho)*e
        q = rot(sign*phi-rho)*plate*e
        B, D = (p+q)/2, (p-q)/2
        for z, val in zip([B[0], B[1], D[0], D[1]], [.72, .135, .01, .135]):
            near(abs(z)**2, val)
        dark.append(D)

    def power(vec, angle):
        return abs(vec[0]*m.cos(angle)+vec[1]*m.sin(angle))**2

    near(power(dark[0], pi/4), .08833464, 5e-9)
    near(power(dark[1], pi/4), .10565515, 5e-9)
    values = [abs(power(dark[0], j*pi/720)-power(dark[1], j*pi/720)) for j in range(720)]
    near(max(values), .0173205, 5e-8)
    for j in (180, 540):
        near(values[j], max(values))


if __name__ == "__main__":
    structure()
    print("TeX structure PASS (4 files)")
    for number, test in zip(("7.6", "7.7", "7.8", "7.9", "7.10", "8.6", "8.7", "8.8", "8.9", "8.10"),
                            (u76, u77, u78, u79, u710, u86, u87, u88, u89, u810)):
        before = count
        test()
        print(f"{number} PASS ({count-before} checks)")
    print("10/10 PASS")
