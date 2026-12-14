"""단원 1, 2 검산. Python 3.9 이상, sympy와 mpmath 필요. 파일은 읽기만 한다."""
import re
from pathlib import Path

import mpmath as mp
import sympy as sp

mp.mp.dps = 40
ROOT = Path(__file__).resolve().parents[1] / "tex"
mu0 = 4 * mp.pi * mp.mpf("1e-7")
count = 0
solutions = {}


def check(ok, msg):
    global count
    if not ok:
        raise AssertionError(msg)
    count += 1


def zero(*exprs):
    for expr in exprs:
        residue = sp.simplify(expr)
        check(residue == 0, f"잔차 {residue}")


def close(x, y, tol=1e-12):
    check(abs(x-y) <= tol * max(1, abs(y)), (x, y))


def printed(x, literal):
    """본문의 마지막 표시 자리에서 반 단위 이내인지 확인한다."""
    check(literal in solutions[current], (current, literal))
    places = len(literal.partition(".")[2])
    check(abs(x - mp.mpf(literal)) <= mp.mpf(".500001") * 10**(-places),
          (current, x, literal))


def structure():
    for unit in (1, 2):
        for kind, env in (("problems", "hardprob"), ("solutions", "hardsol")):
            key = env[4:]
            doc = (ROOT / kind / f"{key}0{unit}.tex").read_text(encoding="utf-8")
            check(doc.startswith(r"\unit{") and doc.splitlines()[0].endswith(
                rf"\label{{{key}:ch{unit}}}"), key)
            check(not re.search(r"\\(?:documentclass|usepackage|newcommand|definecolor)"
                                r"|\\begin\{document\}|\$\$|[★☆×→≤≥°Ωμπθλε]", doc), key)
            stack = []
            for action, name in re.findall(r"\\(begin|end)\{([^}]+)\}", doc):
                if action == "begin":
                    stack.append(name)
                else:
                    check(stack and stack.pop() == name, name)
            check(not stack and doc.count("{") == doc.count("}"), key)
            blocks = doc.split(r"\begin{" + env + "}")[1:]
            check(len(blocks) == 5, key)
            if key == "prob":
                titles = {}
            for j, block in enumerate(blocks, 1):
                ident = f"{unit}.{j}"
                fields = re.findall(r"\{([^{}]+)\}", block.splitlines()[0])
                check(fields[0] == ident and fields[-1] == f"{unit}-{j}", fields)
                if key == "prob":
                    titles[ident] = fields[1]
                    check(fields[2] in ("난이도 4/5", "난이도 5/5") and
                          block.count(r"\item") == 3 and r"(\alph*)" in block, ident)
                else:
                    check(fields[1] == titles[ident] and r"\boxed{" in block and
                          block.count(r"\stp{") >= 3 and
                          re.search(r"\\end\{caution\}\s*\\end\{hardsol\}", block), ident)
                    solutions[ident] = block


a, b, g, h, m, q, v, L, t, R, C, k, F = sp.symbols("a b g h m q v L t R C k F", positive=True)
x, y, z, phi, theta = sp.symbols("x y z phi theta", real=True)
pi, sin, cos, diff, integ = sp.pi, sp.sin, sp.cos, sp.diff, sp.integrate


def u11():
    c = cos(theta)
    r = sp.Matrix([a*c*cos(phi), a*sin(phi), -a*sin(theta)*cos(phi)])
    force = r.diff(phi).cross(sp.Matrix([0, 0, b-g*r[0]**2]))
    loop = lambda f: integ(sp.expand(f), (phi, 0, 2*pi))
    Q = g*a**2/4
    U = -pi*a**2*(b*c-Q*c**3)  # NI=1
    zero(*(loop(f) for f in force), loop(r.cross(force)[1])+diff(U, theta))
    curv = diff(U, theta, 2)/(pi*a**2)
    zero(curv-c*(b-3*Q*c**2+6*Q*sin(theta)**2),
         curv.subs(theta, 0)-(b-3*Q), curv.subs(theta, pi)+(b-3*Q),
         curv.subs(b, 3*Q*c**2)-6*Q*c*sin(theta)**2)
    critical = U.subs(b, 3*Q)/(pi*a**2)
    for angle, sign in ((0, 1), (pi, -1)):
        zero(diff(critical, theta, 4).subs(theta, angle)/24-sign*3*Q/4)
    zero(integ(cos(phi)**2,(phi,0,2*pi))-pi,integ(cos(phi)**4,(phi,0,2*pi))-3*pi/4)
    printed(160*.1**2/4, "0.400")
    c0 = mp.sqrt(.30/(3*160*.1**2/4))
    printed(mp.degrees(mp.acos(c0)), "60")
    printed(mp.sqrt(200*mp.pi*.1**2*6*.4*c0*(1-c0**2)/.02), "16.81")


def turning(j):
    # s=1-u^2로 전환점 특이성을 없애고 독립적인 베타 함수 값과 대조
    value = mp.quad(lambda u: 2*(1-u*u)**j /
                    mp.sqrt((2-u*u)*(1+(1-u*u)**2)), [0, 1])
    close(value, mp.beta(mp.mpf(j+1)/4, .5)/4, 1e-30)
    return value


def u12():
    r = sp.Matrix([a*cos(phi), a*sin(phi), h])
    cross = r.diff(phi).cross(sp.Matrix([0, 0, z])-r)
    zero(*(integ(f, (phi, 0, 2*pi))-target for f, target in zip(cross, (0, 0, 2*pi*a*a))))
    f = (a*a+z*z)**(-sp.Rational(3, 2))
    zero(diff(f, z, 2)-3*(4*z*z-a*a)/(a*a+z*z)**sp.Rational(7, 2))
    field = (f.subs(z,z-h)+f.subs(z,z+h)).subs(h,a/2)/2
    zero(field.subs(z,0)-(sp.Rational(4,5))**sp.Rational(3,2)/a**3)
    series = sp.series(field/field.subs(z,0), z, 0, 6).removeO()
    zero(series-1+sp.Rational(144,125)*(z/a)**4)
    bc = mu0*100/.1*(4/5)**1.5
    D = 144*.5*bc/(125*.1**4)
    T = 4/.005*mp.sqrt(.01/(2*D))*turning(0)
    printed(bc*1000, "0.8992")
    printed(turning(0), "1.31103")
    printed(T, "32.59")
    close(T, 4*mp.quad(lambda u: .005*mp.sqrt(.01/(2*D*.005**4)) /
                       mp.sqrt(1+mp.sin(u)**2), [0,mp.pi/2]))


def u13():
    # 직접 적분에 해당하는 복소 푸리에 계수와 임의 내부점의 원래 적분
    for j in range(5):
        K = 2*cos(phi)+5*cos(2*phi)
        zero(integ(K*cos((j+1)*phi), (phi,0,2*pi)) - pi*([2,5,0,0,0][j]),
             integ(K*sin((j+1)*phi), (phi,0,2*pi)))
    G = mu0*5000/.2
    for w in (0, -.04, .025+.06j, -.055-.02j):
        B = mu0*.1/(2*mp.pi)*mp.quad(
            lambda p:(2000*mp.cos(p)+5000*mp.cos(2*p))/(w-.1*mp.exp(1j*p)),
            [0,mp.pi,2*mp.pi])
        close(B, -mu0*1000-G*w)
    A = sp.Matrix([g*x+b,-g*y]).jacobian([x,y])
    zero(A.det()+g*g, *(A-sp.diag(2*g,0)+g*sp.eye(2)))
    printed(-.1*2000/5000*100, "-4.00")
    printed(G, "0.03142")
    printed(20*G, "0.6283")
    printed(mp.sqrt(10*G/.02), "3.963")


def u14():
    u, c, n = sp.symbols("u c n", real=True)
    # 독립 위상 phi=n*방위각. 한 바퀴 평균은 한 주기의 평균과 같다.
    r = a+u*cos(phi)+c*u*u/a
    ds = sp.sqrt(r*r+(n*u*sin(phi))**2)
    H = integ((b+g*(x-a))*x,(x,a,r))
    def second(f):
        return integ(diff(f,u,2).subs(u,0)/2,(phi,0,2*pi))
    zero(second(ds)-pi/a*(2*c+n*n/2),
         -second(H).subs(c,-n*n/4)-pi/2*((n*n-1)*b-a*g))
    for first in (1, 2):
        check([j for j in range(first,10) if j*j-1-4 < 0] == list(range(first,3)), first)
    # 사차장에 대한 실제 둘레와 선속의 이차 변화량 (a=B_a=I=1)
    for j in (1, 2, 3):
        def values(e):
            radius = lambda p: 1+e*mp.cos(j*p)-j*j*e**2/4
            length = mp.quad(lambda p:mp.hypot(radius(p),j*e*mp.sin(j*p)),[0,2*mp.pi])
            energy = -mp.quad(lambda p:radius(p)**6/6,[0,2*mp.pi])
            return length, energy
        e = mp.mpf("1e-8")
        length, energy = values(e)
        close((length-2*mp.pi)/e**2, 0)
        close((energy+mp.pi/3)/e**2, mp.pi*(j*j-5)/2)


def u15():
    vy = -q*b*x**2/(2*m)
    vx2 = v**2-vy**2
    length = sp.sqrt(2*m*v/(q*b))
    zero(m*diff(vy,x)+q*b*x, m*diff(vx2,x)/2-q*b*x*vy,
         vx2.subs(x,length), vy.subs(x,length)+v)
    length = mp.sqrt(2*2e-26*4e4/1.6e-19)
    T, dy = 4*length*turning(0)/4e4, -4*length*turning(2)
    for value, literal in ((turning(0),"1.31103"),(turning(2),"0.59907"),
                           (length,"0.100"),(T*1e6,"13.11"),(dy,"-0.2396"),
                           (dy/T/1e4,"-1.828"),(-dy/T/4e4,"0.45695")):
        printed(value, literal)


def u21():
    s, d, J = sp.symbols("s d J", positive=True)
    rho = sp.symbols("rho", positive=True)
    enclosed = integ(2*pi*x*(s*s-x*x),(x,0,rho))
    zero(enclosed/(2*pi*rho**2)-(s*s/2-rho**2/4))
    r = sp.Matrix([x-h,y])
    aux = (s*s/2-r.dot(r)/4)*r
    P = J*sp.Matrix([x,y])/2+g*aux.diff(h).subs(h,0)/2
    zero(diff(P[0],x)+diff(P[1],y)-J-g*x,diff(P[1],x)-diff(P[0],y))
    delta = P.subs({s:R,x:x+d})-P.subs({s:a,J:J+g*d})
    center = J*d/2+g*(3*d*d-2*R*R+2*a*a)/8
    zero(delta[0]-center-g*d*x/4, delta[1]+g*d*y/4,
         (delta[0]-center)**2+delta[1]**2-(g*d/4)**2*(x*x+y*y))
    pc = center.subs({J:10**6,g:10**7,d:.02,R:.05,a:.01})
    deviation = 1e7*.02*.01/4
    printed(float(pc),"5500")
    printed(mu0*float(pc)*1000,"6.912")
    printed(mu0*deviation*1000,"0.6283")
    printed(100*deviation/float(pc),"9.09")
    # 공동 중심에서 광선별로 남아 있는 도체를 직접 적분
    def ray(p):
        c = mp.cos(p)
        end = mp.sqrt(.05**2-.02**2*mp.sin(p)**2)-.02*c
        return -c*(1.2e6*(end-.01)+1e7*c*(end**2-.01**2)/2)
    close(mp.quad(ray,[0,2*mp.pi])/(2*mp.pi),float(pc))


def u22():
    s, p = sp.symbols("s p",positive=True)
    f = sp.log(1+1/s)
    zero(integ(1/x,(x,a*s,a*(s+1)))-f,
         -diff(s**p*f,s)-s**(p-1)*(1/(1+s)-p*f),
         diff((s+1)*f,s)-f+1/s,
         1/(a*s)-1/(a*(s+1))-1/(a*s*(s+1)),
         sp.limit((s+1)*f,s,sp.oo)-1)
    # 외력의 일률과 시간 의존 장이 하는 일의 합
    emf_motion = k*s**p*v/(a*s*(s+1))
    emf_field = -k*p*s**p*v*f/(a*s)
    induced = (emf_motion + emf_field)/R
    force = -k*s**p*induced*(1/(a*s)-1/(a*(s+1)))
    zero(-force*v+induced*emf_field-R*induced**2)
    K = mu0*100*.2/(2*mp.pi)
    root = mp.findroot(lambda u:1/(u+1)-.8*mp.log1p(1/u),(1,2))
    time = .1*(root-1)/.5
    charge = -K*100/2*(root**.8*mp.log1p(1/root)-mp.log(2))
    def current(t):
        u = 1+5*t
        return K*100*5*u**(-.2)*(1/(1+u)-.8*mp.log1p(1/u))/2
    close(mp.quad(current,[0,time]),charge,1e-18)
    check(current(0)<0<current(1), "전류 반전")
    printed(root,"1.69273")
    printed(.1*root,"0.1693")
    printed(time,"0.1385")
    printed(charge*1e6,"-2.825")


def u23():
    T = sp.symbols("T",positive=True)
    M = m+C*k**2
    tau, steady = R*m*C/M, C*k*F/M
    u = 1-sp.exp(-T/tau)
    i = steady*(1-sp.exp(-t/tau))
    charge = steady*(t-tau*(1-sp.exp(-t/tau)))
    speed = F*t/M+k*steady*tau/m*(1-sp.exp(-t/tau))
    post_i = steady*u*sp.exp(-t/tau)  # 전환 순간을 새 시간 원점으로 둔다.
    post_q = charge.subs(t,T)+steady*u*tau*(1-sp.exp(-t/tau))
    post_v = (F*T-k*post_q)/m
    for I, Q, V, drive in ((i,charge,speed,F),(post_i,post_q,post_v,0)):
        zero(diff(Q,t)-I, R*I+Q/C-k*V, m*diff(V,t)-drive+k*I,
             diff((m*V**2+Q**2/C)/2,t)+R*I**2-drive*V)
    for before, after in ((i,post_i),(charge,post_q),(speed,post_v)):
        zero(before.subs(t,T)-after.subs(t,0))
    heat = R*steady**2*(T-tau*u)
    zero(sp.limit(post_q,t,sp.oo)-steady*T,sp.limit(post_v,t,sp.oo)-F*T/M,
         R*(integ(i**2,(t,0,T))+integ(post_i**2,(t,0,sp.oo)))-heat,
         F*integ(speed,(t,0,T))-F**2*T**2/(2*M)-heat)
    end = .4*mp.log(2)
    data = {m:.1,C:.4,R:2,k:.5*2/mp.sqrt(3)*mp.cos(mp.pi/6),F:.1*10*.5,T:end,t:end}
    for expr, literal in ((tau,"0.40"),(steady,"0.50"),(speed,"1.193"),
                          (charge,"0.03863"),(F*T/M,"0.6931"),(steady*T,"0.1386"),
                          (heat,"0.03863")):
        printed(float(expr.subs(data)),literal)


def u24():
    k1,k2,w1,w2 = sp.symbols("k1 k2 w1 w2",real=True)
    j1,j2 = sp.symbols("j1 j2",positive=True)
    zero(integ(x*b*(1-g*(x/a)**2),(x,0,a))-b*a*a*(2-g)/4)
    S = k1**2/j1+k2**2/j2
    d = k1*w1-k2*w2
    I = d/R*sp.exp(-S*t/R)
    Q = d/S*(1-sp.exp(-S*t/R))
    W1, W2 = w1-k1*Q/j1, w2+k2*Q/j2
    zero(diff(Q,t)-I,k1*W1-k2*W2-R*I,j1*diff(W1,t)+k1*I,j2*diff(W2,t)-k2*I,
         diff(k2*j1*W1+k1*j2*W2,t),diff((j1*W1**2+j2*W2**2)/2,t)+R*I**2,
         (j1*(w1**2-(w1-k1*d/S/j1)**2)+j2*(w2**2-(w2+k2*d/S/j2)**2))/2-d**2/(2*S))
    K1,K2 = [mp.quad(lambda r:r*(1-beta*(r/.2)**2),[0,.2]) for beta in (0,3)]
    coeff = (K1**2+K2**2)/.001
    total = 100*K1/coeff
    for value, literal in ((K1,"0.020"),(K2,"-0.010"),(.5/coeff,"1.00"),
                           (total,"4.00"),(100-K1*total/.001,"20"),
                           (K2*total/.001,"-40"),(total**2*coeff/2,"4.00")):
        printed(value,literal)
    close(mp.quad(lambda u:(100*K1)**2/.5*mp.exp(-2*coeff*u/.5),[0,mp.inf]),4)


def u25():
    B = b*(1-x/L)
    V = a**2*b**2*L/(3*m*R)
    speed = v-V*(1-(1-x/L)**3)
    zero(diff(integ(B,(x,0,y)),y)-B.subs(x,y),m*diff(speed,x)+a**2*B**2/R,
         speed.subs(x,L)-v+V,speed.subs(x,2*L)-v+2*V)
    u = 1+2*V*t/L
    X = L*(1-u**(-sp.S.Half))
    vel = V*u**(-sp.Rational(3,2))
    heat = m*V**2/2*(1-u**(-3))
    zero(diff(X,t)-vel, speed.subs({x:X,v:V})-vel,
         m*diff(vel,t)+a**2*B.subs(x,X)**2*vel/R,
         diff(heat,t)-a**2*B.subs(x,X)**2*vel**2/R)
    stop = sp.symbols("stop", positive=True)
    zero(diff(speed,x).subs(x,stop)+a**2*B.subs(x,stop)**2/(m*R),
         diff(speed,x,2).subs(x,L),diff(speed,x,3)-(-6*V/L**3))
    threshold = .3**2/(3*.05*.2)
    printed(threshold,"3.00")
    for initial, result, expected in ((3,"1.000","0.225"),(5,"1.874","0.625"),(8,"2.00","1.500")):
        velocity = lambda r:initial-threshold*(1-(1-r)**3)
        end = 1 if initial==3 else (mp.findroot(velocity,1.9) if initial==5 else 2)
        printed(end if initial<=2*threshold else velocity(end), result)
        energy = mp.quad(lambda r:.3**2*(1-r)**2*velocity(r)/.2,[0,end])
        close(energy,.05/2*(initial**2-velocity(end)**2))
        printed(energy,expected)


if __name__ == "__main__":
    structure()
    print(f"TeX PASS ({count})")
    for verify in (u11,u12,u13,u14,u15,u21,u22,u23,u24,u25):
        current = ".".join(verify.__name__[1:])
        start = count
        verify()
        print(f"{current} PASS ({count-start})")
    print(f"10/10 PASS, {count} checks")
