"""단원 3, 4 검산. Python 3 + SymPy (mpmath 포함). 실행 위치 무관."""
from pathlib import Path
import re
import math
import sympy as s
import mpmath as mp

mp.mp.dps = 35
t, x, a, r, R, L, m, c, w, E, V = s.symbols("t x a r R L m c w E V", positive=True)
ep, mu, sig, d, g, k, b = s.symbols("epsilon mu sigma d g k b", positive=True)
exp, sqrt, pi, oo = s.exp, s.sqrt, s.pi, s.oo
D, integ = s.diff, s.integrate
count = 0


def check(ok, info):
    global count
    if not ok:
        raise AssertionError(info)
    count += 1


def eq(*residuals):
    """각 항등식의 잔차가 기호적으로 0인지 판정한다."""
    for expr in residuals:
        z = s.simplify(s.sympify(expr).rewrite(s.erf))
        if z != 0:
            z = s.factor(s.expand_power_exp(z))
        check(z == 0, z)


def nums(actual, expected):
    """해설에 표시한 마지막 자릿수의 반 단위 이내인지 검사한다."""
    check(len(actual) == len(expected), "size")
    for value, printed in zip(actual, expected):
        check(abs(float(value) - float(printed)) <=
              0.500001 * 10 ** (-len(printed.partition('.')[2])), (value, printed))


def u31():
    A, B, H = s.symbols("R1 R2 Rm", positive=True)
    n = s.Symbol("n",integer=True)
    p, h = B*H/(B+H), B/(B+H)
    i = (1-n*h)*E/(A+p)*(1-exp(-(A+p)*t/L))
    vm = n*(1-h)*E-p*i
    j = -i-vm/H
    eq(L*D(i,t)+A*i-B*j-E, vm-B*j-n*E, i.subs(t,0),
       (1-n*h)/h-(1+H/B-n),
       s.limit(vm.subs(n,1)-vm.subs(n,0),H,oo)-E,
       s.limit(i,t,oo)-(1-n*h)*E/(A+p))
    tau = L/(A+p)
    data = {A:2,B:6,H:3,E:12,n:2,L:s.Rational(5,1000)}
    when = tau.subs(data)*s.log(4)
    sample = {**data,t:when}
    eq(tau.subs(data)*1000-s.Rational(5,4), vm.subs(sample)-s.Rational(19,2),
       i.subs(sample)+s.Rational(3,4), j.subs(sample)+s.Rational(29,12),
       vm.subs(sample)/3-s.Rational(19,6))
    nums([when*1000], ["1.733"])


def u32():
    # w=qB0/m, a=alpha. 각운동량과 일은 단위 질량 기준.
    v = a*w*R/4
    ell = integ(w*a*r**3/R**2,(r,0,R))
    rho = v/w
    X, Y = R+rho-rho*s.cos(w*t), rho*s.sin(w*t)
    rr = X**2+Y**2
    eq(ell-R*v, ell**2/(2*R**2)-a**2*w**2*R**2/32,
       D(X,t,2)-w*D(Y,t), D(Y,t,2)+w*D(X,t),
       D(X*D(Y,t)-Y*D(X,t)+w*rr/2,t),
       rr-((R+rho)**2+rho**2-2*rho*(R+rho)*s.cos(w*t)),
       rr.subs(t,0)-R**2, rr.subs(t,pi/w)-R**2*(1+a/2)**2)
    data = {a:4,w:2e5*.05,R:.04}
    nums([z.subs(data) for z in (w,v,v**2/2,R+2*rho,1000*pi/w)],
         ["10000","400","80000","0.120","0.314"])


def u33():
    # T, U는 서로 독립적인 양의 시정수로 놓고 적분 후 물리량을 복원한다.
    T, U, I = s.symbols("T U I", positive=True)
    l, M = R*(T+U)/2, R*(T-U)/2
    f, h = exp(-t/T), exp(-t/U)
    i, j = I*(f+h)/2, I*(f-h)/2
    energy = l*(i*i+j*j)/2+M*i*j
    eq(l*D(i,t)+M*D(j,t)+R*i, l*D(j,t)+M*D(i,t)+R*j,
       i.subs(t,0)-I,j.subs(t,0),D(energy,t)+R*(i*i+j*j),
       energy.subs(t,0)-l*I**2/2)
    tp = T*U*s.log(T/U)/(T-U)
    peak = I*(1-U/T)*exp(-tp/T)/2
    eq((1/U-1/T)*tp-s.log(T/U), D(j,t).subs(h,f*U/T),
       j.subs(h,f*U/T).subs(t,tp)-peak)
    q1, q2 = [integ(s.expand(R*z**2),(t,0,oo)) for z in (i,j)]
    eq(q1+q2-l*I**2/2, q2-I**2*M**2/(4*l),
       q1-I**2*l*(2-(M/l)**2)/4)
    data = {T:s.Rational(18,3000),U:s.Rational(6,3000),R:3,I:4}
    nums([z.subs(data) for z in (l*1000,M*1000,tp*1000,peak,q1*1000,q2*1000)],
         ["12","6","3.296","0.770","84","12"])
    eq(s.limit(tp,U,0,dir='+'),s.limit(peak,U,0,dir='+')-I/2)


def u34():
    X = s.Symbol("X",real=True)
    Z = R+s.I*X
    i, j = V*Z/(Z**2+k**2), -s.I*k*V/(Z**2+k**2)
    den = (X**2+R**2-k**2)**2+4*R**2*k**2
    P = R*V**2*k**2/den
    eta = k**2/(R**2+X**2+k**2)
    eq(Z*i+s.I*k*j-V, Z*j+s.I*k*i, V/i-Z-k**2/Z,
       s.im(Z+k**2/Z)-X*(1-k**2/(R**2+X**2)),
       R*j*s.conjugate(j)-P, P-eta*R*(i*s.conjugate(i)+j*s.conjugate(j)),
       D(den,X)-4*X*(X**2+R**2-k**2),
       P.subs(X,0)-R*V**2*k**2/(R**2+k**2)**2,
       eta.subs(X,sqrt(k**2-R**2))-s.Rational(1,2),
       D(den,X,2).subs(X,0)-4*(R**2-k**2),
       P.subs(X,sqrt(k**2-R**2))-V**2/(4*R))
    for target, C, power, eff in [(-3,"76.92","36.00","0.500"),
                                   (3,"142.86","36.00","0.500"),
                                   (0,"100","34.27","0.610")]:
        cap = 1/(1000*(1000*.010-target))
        z = 4+1j*(1000*.010-1/(1000*cap))
        i1 = 24/(z+(1000*.005)**2/z)
        i2 = -5j*i1/z
        nums([cap*1e6,4*abs(i2)**2,4*abs(i2)**2/(24*i1.real)], [C,power,eff])


def u35():
    # g^2=mL(nu^2+gamma^2), R=2L gamma.
    nu, y, v0 = s.symbols("nu gamma v0",positive=True)
    mass = g**2/(L*(nu**2+y**2))
    v = v0*exp(-y*t)*(s.cos(nu*t)+y/nu*s.sin(nu*t))
    i = g*v0/(L*nu)*exp(-y*t)*s.sin(nu*t)
    pos = (L*i+2*L*y*mass*(v0-v)/g)/g
    eq(mass*D(v,t)+g*i,L*D(i,t)+2*L*y*i-g*v,
       D(pos,t)-v,pos.subs(t,0),D(mass*v*v/2+L*i*i/2,t)+2*L*y*i*i,
       v.subs(t,0)-v0,i.subs(t,0),v.subs(t,pi/nu)+v0*exp(-y*pi/nu))
    for shape, delta in [(s.cosh(a*t)+y*s.sinh(a*t)/a,a**2),(1+y*t,0)]:
        z = exp(-y*t)*shape
        eq(D(z,t,2)+2*y*D(z,t)+(y**2-delta)*z,D(z,t).subs(t,0))
    ts = (pi-s.atan(nu/y))/nu
    eq(v.subs(t,ts),L*i.subs(t,ts)**2-mass*v0**2*exp(-2*y*ts),
       s.limit(pos,t,oo)-2*L*y*mass*v0/g**2)
    data = {nu:s.sqrt(3),y:1,v0:3,g:2,L:1}
    end = ts.subs(data)
    current = s.lambdify(t,i.subs(data),"mpmath")
    speed = s.lambdify(t,v.subs(data),"mpmath")
    stop = mp.mpf(str(end.evalf(35)))
    heat = mp.quad(lambda u: 2*current(u)**2,[0,stop])
    final = mp.quad(speed,[0,2,5,10,20,40,80])
    nums([mass.subs(data),end,heat,-speed(mp.pi/mp.sqrt(3)),final,
          current(stop),mp.quad(speed,[0,stop])-final],
         ["1.000","1.209","4.099","0.489","1.500","0.895","0.448"])


def u41():
    field = E*exp(-2*sig*t/ep)
    sigma = sig*(1+2*r**2/R**2)
    J = sigma*field+ep*D(field,t)
    B = mu*sig*field*r*(r**2/R**2-1)/2
    eq(2*integ(sigma*r,(r,0,R))/R**2-2*sig, J.subs(r,R/sqrt(2)),
       integ(J*r,(r,0,R)), mu*integ(J*r,(r,0,a))-a*B.subs(r,a),
       B.subs(r,0), B.subs(r,R), D(B,r).subs(r,R/sqrt(3)))
    U = ep*E**2*pi*R**2*d/2
    W = integ(-field*B.subs(r,a)*2*pi*a*d/mu,(t,0,oo))
    Q = integ(integ(sigma*field**2*2*pi*r*d,(r,0,a)),(t,0,oo))
    y = a**2/R**2
    eq(W/U-y*(1-y)/2, Q/U-y*(1+y)/2, W+Q-U*y,
       D(W,a).subs(a,R/sqrt(2)),(W/U).subs(a,R/sqrt(2))-s.Rational(1,8))


def u42():
    u, h = x/a,c*t/a
    f = (1+u-h)*E*exp(-(u-h)**2)
    j = -(u+h)*E*exp(-(u+h)**2)
    e, B = f+j,(f-j)/c
    eq(e.subs(t,0)-E*exp(-u**2), c*B.subs(t,0)-(1+2*u)*E*exp(-u**2),
       D(e,t)+c**2*D(B,x),D(B,t)+D(e,x),
       D(f,t)+c*D(f,x),D(j,t)-c*D(j,x),
       (e**2+c**2*B**2)/2-f**2-j**2, e*c*B-f**2+j**2)
    for z in (e,B):
        eq(D(z,t,2)-c**2*D(z,x,2))
    A = ep*a*E**2*sqrt(pi/2)
    p, q = [ep*integ(z.subs(t,0)**2,(x,-oo,oo)) for z in (f,j)]
    flux = (ep*c**2*e*B).subs(x,0)
    eq(p-5*A/4,q-A/4,c*(p-q)/(p+q)-2*c/3,
       flux-ep*c*E**2*(1-2*h)*exp(-2*h**2),flux.subs(t,a/(2*c)))
    exact = exp(-s.Rational(1,2))/2-sqrt(pi/8)*s.erfc(1/sqrt(2))
    tail = mp.quad(lambda z:(2*z-1)*mp.exp(-2*z*z),[.5,mp.inf])
    check(abs(tail-mp.mpf(str(exact.evalf(34)))) < 1e-30,tail)
    nums([.600/(2*3e8)*1e9,2*3e8/3/1e8],["1.00","2.00"])


def u43():
    psi = k*x-w*t
    A = E*exp(-a*x)
    e, B = A*s.cos(psi),A*(k*s.cos(psi)-a*s.sin(psi))/w
    sigma = 2*a*k/(mu*w)
    eq(D(B,t)+D(e,x),-D(B,x)-mu*sigma*e-(k*k-a*a)/w**2*D(e,t),
       (A**2/E**2).subs(x,s.log(2)/(2*a))-s.Rational(1,2),
       B-A*sqrt(k*k+a*a)*s.cos(psi+s.atan(a/k))/w)
    S = k*A**2/(2*mu*w)
    eq(integ(e*B/mu,(t,0,2*pi/w))*w/(2*pi)-S,
       integ(sigma*e**2,(t,0,2*pi/w))*w/(2*pi)+D(S,x),
       S.subs(x,s.log(2)/(2*a))-S.subs(x,0)/2,
       integ(sigma*A**2/2,(x,0,oo))-S.subs(x,0))
    data = {k:5,a:3,E:120,mu:4*s.pi/10**7,c:3*10**8}
    data[w] = (c*sqrt(k*k-a*a)).subs(data)
    nums([z.subs(data) for z in (w/10**9,sigma,180*s.atan(a/k)/pi,
          c*sqrt(k*k+a*a)/w,s.log(2)/(2*a),S.subs(x,0))],
         ["1.20","0.01989","30.96","1.458","0.1155","23.87"])


def u44():
    n = s.Symbol("n",integer=True,positive=True)
    ratio = (1+b)/(1-b)
    T = (t+L/c)/(1-b)
    arrival = 2*T-t
    tn = L*(ratio**n-1)/(b*c)
    # B>1은 왕복 시간 배율. 정수 지수의 부호 분기를 피하도록 먼저 B로 합산한다.
    B = s.Symbol("B",positive=True)
    impulse = E*(1-B**(-n))/(b*c)
    eq((ratio+1)/(ratio-1)-1/b,
       (impulse-impulse.subs(n,n-1)).subs(b,(B-1)/(B+1))
       -E*(B**(1-n)+B**(-n))/c)
    impulse = impulse.subs(B,ratio)
    eq(c*(T-t)-L-b*c*T,arrival-ratio*t-2*L/(c*(1-b)),
       arrival.subs(t,tn)-tn.subs(n,n+1),tn.subs(n,0),
       arrival.subs(t,t+d)-arrival-ratio*d,
       tn.subs(n,n+1)-tn-ratio*(tn-tn.subs(n,n-1)),
       b*c*impulse-E*(1-ratio**(-n)),
       s.limit(tn,b,0)-2*n*L/c,s.limit(impulse,b,0)-2*n*E/c)
    # 독립적으로 각 반사 사건에서 도플러 변환 및 운동량 전달을 누산한다.
    time, freq, width, energy, J = 0,480,10,.008,0
    for _ in range(3):
        hit = (1.5+3e8*time)/(3e8-1e8)
        time = hit+(1.5+1e8*hit)/3e8
        factor = math.sqrt((3e8-1e8)/(3e8+1e8))**2
        J += energy*(1+factor)/3e8
        energy *= factor
        freq *= factor
        width /= factor
    nums([time*1e9,freq,width,J*1e11,(.008-energy)*1000,energy*1000],
         ["105","60","80","7.00","7.00","1.00"])
    check(math.isclose(.008-energy,J*1e8),J)


def u45():
    u, z = s.symbols("u z",positive=True)
    gamma = 1/sqrt(1-b*b)
    freq, p = gamma*(1-b*u),gamma*(u-b)
    H = 1-2*b*u+b*b
    ratio = H/(1-b*b)
    ur = (2*b-(1+b*b)*u)/H
    eq(gamma*(freq-b*p)-ratio,gamma*(b*freq-p)-ratio*ur,
       ratio*(1-b*ur)-(1-b*u),ratio**2*(1-ur**2)-(1-u**2),
       ur-b-(b-u)*(1-b*b)/H,D(ratio,b)-2*ur*H/(1-b*b)**2,
       1-ratio-b*(u-ratio*ur),ratio.subs(u,1)-(1-b)/(1+b),ur.subs(u,1)+1)
    star = u/(1+sqrt(1-u*u))
    eq(ur.subs(b,star),ratio.subs(b,star)-sqrt(1-u*u),
       ratio.subs(b,0)-1,ratio.subs(b,u)-1)
    roots = [(u+sign*sqrt(z*z+u*u-1))/(1+z) for sign in (-1,1)]
    for root in roots:
        eq((1+z)*root**2-2*u*root+1-z)
    data = {u:s.Rational(3,5),z:s.Rational(13,15)}
    lo, hi = [root.subs(data) for root in roots]
    eq(lo-s.Rational(1,7),hi-s.Rational(1,2),ur.subs(b,hi).subs(data)-s.Rational(5,13))
    check(ur.subs(b,lo).subs(data)<0,"branch")
    J = .015/3e8*(u-ratio*ur).subs(b,hi).subs(data)
    nums([hi*3,600*ratio.subs(b,hi).subs(data),J*1e11,J*hi*3e11],
         ["1.50","520","1.33","2.00"])


def structure():
    base = Path(__file__).resolve().parents[1]/"tex"
    for unit in (3,4):
        titles = []
        for kind in ("prob","sol"):
            path = base/("problems" if kind=="prob" else "solutions")/f"{kind}0{unit}.tex"
            src = path.read_text(encoding="utf-8")
            check(src.startswith(r"\unit{") and
                  src.splitlines()[0].endswith(r"\label{"+kind+":ch"+str(unit)+"}"),path)
            check(not re.search(r"\\(?:documentclass|usepackage|newcommand|definecolor|begin\{document\})|\$\$|[★☆×→≤≥°Ωμπθλε]",src),path)
            stack = []
            for mode,env in re.findall(r"\\(begin|end)\{([^}]+)\}",src):
                if mode=="begin":
                    stack.append(env)
                else:
                    check(stack.pop()==env,env)
            check(not stack and src.count("{")==src.count("}"),path)
            entries = src.split(r"\begin{hard"+kind+"}")[1:]
            check(len(entries)==5,path)
            for i,body in enumerate(entries,1):
                fields = re.findall(r"\{([^{}]+)\}",body.splitlines()[0])
                check(fields[0]==f"{unit}.{i}" and fields[-1]==f"{unit}-{i}",fields)
                check(all(f"({ch})" in body for ch in "abc"),fields)
                if kind=="prob":
                    titles.append(fields[1])
                    check(fields[2] in ("난이도 4/5","난이도 5/5"),fields)
                else:
                    check(fields[1]==titles[i-1] and body.count(r"\stp{")>=3
                          and r"\boxed{" in body and body.rstrip().endswith(
                              "\\end{caution}\n\\end{hardsol}"),fields)


if __name__ == "__main__":
    for fn in (u31,u32,u33,u34,u35,u41,u42,u43,u44,u45):
        before = count
        fn()
        print(f"{fn.__name__[1]}.{fn.__name__[2]} PASS ({count-before} checks)",flush=True)
    print(f"10/10 PASS ({count} math checks)")
    structure()
    print("TeX structure PASS")
