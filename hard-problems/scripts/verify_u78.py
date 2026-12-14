"""단원 7, 8 검산. Python 3 + SymPy. 파일을 쓰지 않고 실행한다."""
import cmath
import math as m
import re
from itertools import product
from pathlib import Path

import sympy as s

pi, Q, j = s.pi, s.Rational, s.I
diff, sqrt, exp = s.diff, s.sqrt, s.exp
count = 0


def check(condition, detail):
    global count
    if not condition:
        raise AssertionError(detail)
    count += 1


def eq(lhs, rhs=0):
    residual = s.simplify(lhs - rhs)
    check(residual == 0, residual)


def near(actual, target, rel=1e-10, atol=1e-13):
    check(m.isclose(float(actual), float(target), rel_tol=rel, abs_tol=atol),
          (actual, target))


def pos(names):
    return s.symbols(names, positive=True)


def bisect(f, lo, hi):
    check(f(lo)*f(hi) < 0, (lo, hi))
    for _ in range(65):
        mid = (lo+hi)/2
        if f(mid)*f(lo) > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def u71():
    x, d, a, y, D, n, v = pos("x d a y D n v")
    # 굴절 경로에서 횡방향 위상분을 제외한 단위 두께당 광로
    eq(n**2/sqrt(n**2-v**2)-v*v/sqrt(n**2-v**2), sqrt(n**2-v**2))
    b = pi*a/d
    f = s.integrate(s.cos(2*pi*x*y/d), (y, -a/2, a/2))
    eq(f, a*s.sin(b*x)/(b*x))
    eq(s.integrate(s.sin(2*pi*x*y/d), (y, -a/2, a/2)))
    eq(2+2*s.cos(2*pi*(x-D)), 4*s.cos(pi*(x-D))**2)
    near(.9/(m.sqrt(1.5**2-.6**2)-.8), 1.566, 4e-4)
    check([k for k in range(-10, 11) if abs(1.5+k)<2.5] == [-3,-2,-1,0], "orders")
    for k in (-4, 1):
        eq(s.sin(pi*Q(2,5)*(Q(3,2)+k)))
    # 로그 미분의 각 항을 따로 검증
    B = 2*pi/5
    env = s.sin(B*x)/(B*x)
    eq(diff(env,x)/env, B/s.tan(B*x)-1/x)
    eq(diff(s.sin(pi*x),x)/s.sin(pi*x), pi/s.tan(pi*x))
    g = B/s.tan(B*x)-1/x+pi/s.tan(pi*x)
    eq(diff(g,x), -B**2/s.sin(B*x)**2+1/x**2-pi**2/s.sin(pi*x)**2)
    root = bisect(s.lambdify(x,g,"math"), .01,.99)
    near(root,.474150,0,5e-7)
    near((env*s.sin(pi*x)).subs(x,root)**2,.881284,0,5e-7)


def u72():
    y,H,X,z,A,n = pos("y H X z A n")
    eq(-H+(y+H)*(X*H/(y+H))/X)
    path = sqrt(X**2+z**2*(y+H)**2)-sqrt(X**2+z**2*(y-H)**2)
    eq(s.series(path,z,0,4).removeO(),2*z**2*y*H/X)
    eq(s.series(s.asin(n*s.sin(A))-A,A,0,5).removeO(),
       (n-1)*A+n*(n*n-1)*A**3/6)
    # 길이는 mm. 정확한 경로차와 근축값을 독립적으로 비교한다.
    h, D, a, wave = .75,1500,500,.0005
    lo, hi = [h*(D/u-1) for u in (900,300)]
    near(lo,.5)
    near(hi,3)
    p = wave*D/(2*h)
    near(p,.5)
    lines = [(k+.5)*p for k in range(20) if lo < (k+.5)*p < hi]
    check(lines == [.75,1.25,1.75,2.25,2.75],lines)
    for y in lines:
        near(m.hypot(D,y+h)-m.hypot(D,y-h),wave*y/p,2e-6)
        check(300<D*h/(y+h)<900,y)
    A = h/a/.5
    near(A,.003)
    delta = m.asin(1.5*m.sin(A))-A
    # 스넬 법칙의 삼차 보정과 비교한다.
    near(delta,h/a+1.5*(1.5**2-1)*A**3/6)
    half = (D-a)*.5*A
    near(2*half,3)
    check(sum(abs(k*p)<half for k in range(-10,11))==5,"overlap")
    gamma = m.asin(h/a)
    near(gamma,.0015,5e-7)
    near(wave*D/(2*a*m.sin(gamma)),p)
    near(wave*1e6/2,250)
    near(abs(1+cmath.exp(1j*m.pi)),0)


def u73():
    u,v,z,y0,yf,ys,w = pos("u v z y0 yf ys w")
    eq(u+(1-u*u)*v*z/(1+u*v*z),(u+v*z)/(1+u*v*z))
    def refl(a,b):
        return (a-b)/(a+b)
    U,V = refl(y0,yf),refl(yf,ys)
    eq((U-V)/(1-U*V),(y0*ys-yf**2)/(y0*ys+yf**2))
    R = 4*u**2*s.sin(w/2)**2
    R /= (1-u**2)**2+R
    eq(s.series(R,w,0,4).removeO(),u**2*w**2/(1-u**2)**2)
    q0,qs = .8, m.sqrt(2.92-.36)
    q = m.sqrt(q0*qs)
    nf = m.hypot(q,.6)
    near(nf,1.28062,4e-6)
    common = m.lcm(450,630)
    t = common/(4*q)
    near(t,696.058,1e-6)
    for wave in (450,630):
        check(common//wave%2==1, wave)
        phase = cmath.exp(4j*m.pi*q*t/wave)
        for a,b,c,target in [(q0,q,qs,0),(1/q0,nf**2/q,2.92/qs,.00168695)]:
            r1,r2 = refl(a,b),refl(b,c)
            amplitude = r1+(1-r1*r1)*r2*phase*sum(
                (-r1*r2*phase)**k for k in range(24))
            near(abs(amplitude)**2,target,3e-6)
    err = .01*(1-refl(q0,q)**2)*450/(4*m.pi*q*abs(refl(q0,q)))
    near(err,1.7905,5e-6)
    for wave in (450,630):
        near(R.subs({w:4*pi*q*err/wave,u:refl(q0,q)}),
             1e-4*(450/wave)**2, .001)


def u74():
    r,R,u,v = pos("r R u v")
    eq(s.series(R-sqrt(R**2-r**2),r,0,6).removeO(),r**2/(2*R)+r**4/(8*R**3))
    A,B = (u+v)/2,(u**3+v**3)/8
    eq(((2*A)**3-8*B)/(6*A),u*v)
    eq(B-A**3/4,3*(u+v)*(u-v)**2/32)
    eq(A**3-B,3*u*v*(u+v)/8)
    A,B = Q(25,12),Q(4375,1728)
    S,P = 2*A,((2*A)**3-8*B)/(6*A)
    check(set(s.solve(r*r-S*r+P,r))=={Q(5,2),Q(5,3)}, "curvatures")
    wave = 2*1.5e-4*.002
    near(wave,600e-9)
    n = 1/.750
    near(n,4/3)
    h = 100*wave/(2*n)
    r0 = m.sqrt(h/float(A))
    dr = -float(B/A)*r0**3/2
    near(r0*1e3,3.28634,2e-6)
    near(dr*1e9,-21.57,2e-4)
    exact = bisect(lambda x: sum(x*x/(R+m.sqrt(R*R-x*x)) for R in (.4,.6))-h,0,.01)
    near(exact-r0,dr,2e-5)


def u75():
    z,N,h,n,L,alpha,eta = pos("z N h n L alpha eta")
    k,M = s.symbols("k M",integer=True,positive=True)
    eq(s.summation(z**k,(k,0,M-1)).subs(z,2),2**M-1)
    eq((1-z**N)/(1-z)+z**N,(1-z**(N+1))/(1-z))
    eq((1-z**N)*(1-z**(-N))/((1-z)*(1-1/z)),
       (2-z**N-z**(-N))/(2-z-1/z))
    eq(diff(2*L*((n+h*eta)*(1+h*alpha)-n),h).subs(h,0),2*L*(eta+n*alpha))
    strain = Q(10002,10000)-1
    eq(strain/20,Q(1,100000))
    eq(1/strain,5000)
    near(.5/2,.25)
    # 직접 합성하여 영점과 주극대의 세기를 비교한다.
    for x in (1,1.0002,1.0001):
        amp = sum(cmath.exp(2j*m.pi*k*(x-1)) for k in range(5000))
        expect = 1 if x==1 else (0 if x==1.0002 else 1/(5000*m.sin(.0001*m.pi))**2)
        near(abs(amp/5000)**2,expect)
    low,high = [2*10000*20*(v+1.5e-5) for v in (1.8e-5,2.2e-5)]
    near(low,13.2)
    near(high,14.8)
    red = {500*k for k in range(50) if low*1000<500*k<high*1000}
    blue = {625*k+250 for k in range(50) if low*1000<625*k+250<high*1000}
    check(len(red)==len(blue)==3 and red & blue == {14000},(red,blue))
    X, = red & blue
    near(X/500,28)
    near(X/625,22.4)
    near(X*1e-9/(2*.01*20)-1.5e-5,2e-5)


def u81():
    a,b,t,M,L,X = pos("a b t M L X")
    z = sqrt(M)*X*(b*exp(j*a*t)+a*exp(-j*b*t))/(a+b)
    eq(diff(z,t,2)-j*(a-b)*diff(z,t)+a*b*z)
    eq(z.subs(t,0),sqrt(M)*X)
    eq(diff(z,t).subs(t,0))
    x,q,v,i,k,C,G = pos("x q v i k C G")
    energy = (M*v*v+k*x*x+L*i*i+q*q/C)/2
    eq(diff(energy,x)*v+diff(energy,q)*i+diff(energy,v)*(-k*x-G*i)/M
       +diff(energy,i)*(G*v-q/C)/L)
    g = Q(1,4)*Q(2,5)/Q(1,100)
    W = Q(3,4)/Q(1,100)
    eq(W,1/(Q(1,100)*Q(4,3)))
    eq((sqrt(g*g+4*W)+g)/2,15)
    eq((sqrt(g*g+4*W)-g)/2,5)
    zn = z.subs({M:Q(1,100),X:Q(1,25),a:15,b:5})
    eq(diff(zn,t).subs(t,pi/10))
    eq(zn.subs(t,pi/10),-j/250)
    eq(Q(1,25)**2/(2*Q(4,3)),Q(6,10000))
    for p in range(2,30):
        for q in range(1,p):
            if m.gcd(p,q)==1:
                hits = [k for k in range(1,p+q+1) if (4*k*p)%(2*(p+q))==p+q]
                check((hits[0] if hits else None)==((p+q)//4 if (p+q)%4==0 else None),
                      (p,q))


def u82():
    t,r,R,K,c,d,e = pos("t r R K c d e")
    mu = 1/(e*c*c)
    E,B = K*(t*t+r*r/(2*c*c)),K*t*r/c**2
    eq(diff(r*B,r)/r,diff(E,t)/c**2)
    eq(diff(E,r),diff(B,t))
    eq(diff(s.integrate(2*pi*r*e*E,(r,0,R)),t),2*pi*e*K*t*R**2)
    UE = s.integrate(pi*d*r*e*E**2,(r,0,R))
    UB = s.integrate(pi*d*r*B**2/mu,(r,0,R))
    power = (2*pi*r*d*E*B/mu).subs(r,R)
    H,tau = e*pi*R**2*d*K**2,R/c
    eq(UE,H/2*(t**4+t*t*tau**2/2+tau**4/12))
    eq(UB,H*t*t*tau**2/4)
    eq(power,H*(2*t**3+t*tau**2))
    eq(diff(UE+UB,t),power)
    eq((UB/UE).subs(t,tau),Q(6,19))
    eq((diff(UB,t)/power).subs(t,tau),Q(1,6))
    eq(UE.subs(t,0),H*tau**4/24)
    eq(power.subs(t,-t),-power)


def u83():
    b,I,c,F,u = pos("b I c F u")
    D = (1-b)/(1+b)
    P = I*(1-b)*(1+D)/c
    eq(P,2*I*D/c)
    eq(I*(1-b)*(1-D),P*b*c)
    # u=xi/T, 시간과 운동량은 T, sigma*c 단위
    y = 1+2*F*u
    gamma = (y+1/y)/2
    vel = (y*y-1)/(y*y+1)
    eq(gamma**2*(1-vel**2),1)
    eq(D.subs(b,vel),1/y**2)
    eq(diff(gamma*vel,u)*(1-vel),2*F/y**2)
    eq(diff(gamma,u)*(1-vel),2*F*vel/y**2)
    time = s.integrate(s.cancel(1/(1-vel)),(u,0,u))
    eq(time,u+F*u**2+2*F**2*u**3/3)
    frac = s.integrate(1/y**2,(u,0,1))
    eq(frac,1/(1+2*F))
    eq(F*(1+frac),(gamma*vel).subs(u,1))
    eq(F*(1-frac),gamma.subs(u,1)-1)
    for expr,val in zip((time,vel,1/y**2,frac),(Q(5,3),Q(3,5),Q(1,4),Q(1,2))):
        eq(expr.subs({u:1,F:Q(1,2)}),val)


def u84():
    n,i,h,L,b,x,p = pos("n i h L b x p")
    factor = diff(sqrt(n*n-s.sin(i)**2),n)
    eq(s.limit((factor-1)/i**2,i,0),1/(2*n**2))
    w1,w2 = x+L*b*p,x+L*b*p*h
    eq((w2-w1)/(L*b*(h-1)),p)
    eq((h*w1-w2)/(h-1),x)
    H = 1.5/m.sqrt(1.5**2-.9**2)
    near(H,1.25)
    def invert(a,b):
        a,b = a*250e-9,b*250e-9
        pressure = (b-a)/(.05*2e-10*(H-1))
        shift = a-.05*2e-10*pressure
        return pressure,shift,shift*3e8/(2*1e-4)
    answer = invert(6,7)
    for slope,cycles in ((1,6),(H,7)):
        dx = 2*answer[2]*1e-4/3e8
        near(2*(dx+.05*slope*2e-10*answer[0])/500e-9,cycles)
    for actual,expected in zip(answer,(1e5,5e-7,750000)):
        near(actual,expected)
    corners = [invert(6+a,7+b) for a,b in product((-.01,.01),repeat=2)]
    for k,target in [(0,2000),(2,33750)]:
        near(max(abs(v[k]-answer[k]) for v in corners),target)


def u85():
    n0, sn, lr, lb, k0, l0 = pos("n0 sn lr lb k0 l0")
    eq(n0*s.cos(s.atan(n0)),s.sin(s.atan(n0)))
    index = sn/sqrt(1-(l0*lb/(k0*lr))**2)
    thick = k0*lr/(2*index)
    eq(4*thick**2*(index**2-sn**2),l0**2*lb**2)
    def rp(n1,n2,i,r):
        a,b = n2*m.cos(i),n1*m.cos(r)
        return ((a-b)/(a+b))**2
    i = m.atan(1.5)
    red = m.asin(m.sin(i)/1.5)
    A = 2*red
    near(rp(1,1.5,i,red),0)
    near(rp(1.5,1,red,i),0)
    r = m.asin(m.sin(i)/1.52)
    t = A-r
    e = m.asin(1.52*m.sin(t))
    psi = e-i
    for angle,target in zip((i,A,2*i-A,r,t,e,psi),
                            (56.30993,67.38014,45.23973,33.18893,34.19121,58.66858,2.358647)):
        near(m.degrees(angle),target,0,5e-6)
    near(rp(1,1.52,i,r),1.39472e-5,4e-6)
    near(rp(1.52,1,t,e),5.17181e-4,2e-6)
    def ratio(n):
        return 600/499.8*m.sqrt(1-(m.sin(psi)/n)**2)
    check(1.1998<ratio(1.3)<ratio(1.7)<1.2002,"ratio bounds")
    pairs = [(k,l) for k,l in product(range(1,7),range(1,8))
             if 2*900*1.3<600*k<2*1150*1.7 and ratio(1.3)<l/k<ratio(1.7)]
    check(pairs==[(5,6)],pairs)
    n = bisect(lambda n: ratio(n)-6/5,1.3,1.7)
    thickness = 1500/n
    near(n,1.45518,2e-6)
    near(thickness,1030.80,2e-6)
    for wave,angle in [(600,0),(499.8,psi)]:
        phase = cmath.exp(4j*m.pi*thickness*m.sqrt(n*n-m.sin(angle)**2)/wave)
        coeff = m.sqrt(rp(1,n,angle,m.asin(m.sin(angle)/n)))
        near(abs(coeff*(1-phase)/(1-coeff**2*phase)),0)


def tex_check():
    root = Path(__file__).resolve().parents[1]/"tex"
    for unit in (7,8):
        titles = []
        for folder,prefix,env in [("problems","prob","hardprob"),("solutions","sol","hardsol")]:
            src = (root/folder/f"{prefix}0{unit}.tex").read_text(encoding="utf-8")
            check(src.startswith(r"\unit{") and rf"\label{{{prefix}:ch{unit}}}" in src.splitlines()[0],prefix)
            check(not re.search(r"[★☆×→≤≥°Ωμπθλε]|\$\$|\\(?:documentclass|usepackage|newcommand|definecolor|begin\{document\})",src),prefix)
            stack = []
            for op,name in re.findall(r"\\(begin|end)\{([^}]+)\}",src):
                if op=="begin":
                    stack.append(name)
                else:
                    check(stack.pop()==name,name)
            check(not stack and src.count("{")==src.count("}"),prefix)
            chunks = src.split(r"\begin{"+env+"}")[1:]
            check(len(chunks)==5,prefix)
            for k,chunk in enumerate(chunks,1):
                header = re.findall(r"\{([^{}]+)\}",chunk.splitlines()[0])
                check(header[0]==f"{unit}.{k}" and header[-1]==f"{unit}-{k}",header)
                check(chunk.count("$")%2==0 and all(f"({c})" in chunk for c in "abc"),header)
                if prefix=="prob":
                    titles.append(header[1])
                else:
                    check(header[1]==titles[k-1] and chunk.count(r"\stp{")>=3 and
                          r"\boxed{" in chunk and r"\end{caution}" in chunk,header)


if __name__ == "__main__":
    tex_check()
    print("TeX structure PASS")
    for test in (u71,u72,u73,u74,u75,u81,u82,u83,u84,u85):
        before = count
        test()
        print(f"{test.__name__[1]}.{test.__name__[2]} PASS ({count-before} checks)")
    print("10/10 PASS")
