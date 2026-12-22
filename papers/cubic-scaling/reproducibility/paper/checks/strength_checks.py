"""Independent rational checks for selected finite-size constants.
This checks only specific arithmetic. It is not a formal proof."""
from fractions import Fraction as F
from math import factorial as fact
if not __debug__:raise SystemExit("Run without -O")
N=0
def check(k,b):
    global N
    assert b,k
    N+=1
    print('PASS',k)
def e(x,up=False):
    x=F(x)
    assert 0<=x<=50
    total=F(1)
    term=F(1)
    for j in range(1,121):
        term*=x/j
        total+=term
    return total+(term*x/121/(1-x/122) if up else 0)
from math import comb
D=10**6
def f(s): return F(str(s))
M=[F(1)]+[F(0)]*8
for i in range(64):
    M=[sum(comb(j,a)*M[j-a]*sum(comb(2*a,b)*fact(b) for b in range(2*a+1))/64**a for a in range(j+1)) for j in range(9)]
check('eighth moment',M[8]<6**8)
check('completion', e(F(4*70,66),True)<100 and 100*42**4<150**4 and 150*e(F(10,9),True)<500)
check('lower exponent', (F(2,9)-f(.158))**2>F(4,1000) and F(2,9)**2==F(4,81))
u=f(.158)
check('integral',500*((1+70*u)/(2*u**2)+70)/e(70*u)<3)
check('short and middle', e(f(.064),True)<2 and F(70,1000)<4 and 2+35+3==40)
check('negative moment',32**2>1000 and 32+F(40,32)<34)
check('cheap price lower',16*f(.224)+2*f(4.48)<13 and f(.224)**2>F(1,20) and f(4.48)**2>20 and 26**2<6**2*27 and F(1,20)-F(6,400)>F(1,50))
for k,a,b in [(2,.22,15),(16,.37,25),(26,.381,None)]:
    check('change probability '+str(k),1-1/e(F(k-1,2*k))>f(a) and (b is None or 400*f(a)**2>b))
check('exclude short competitors',f(.12)*e(f(.08),True)<f(.131) and f(.381)-f(.131)==F(1,4))
L=10000
n0=64**2*L
check('chart binomial',e(18)>n0 and F(1,6000)<2*f(.0099)**2 and F(n0,6000)>4*18)
check('chart Bernstein',F(n0,100)/(48+F(32,30)*18**2)>54)
check('score moments',(6-1-f(2.1))**2>4*f(2.1))
check('score mean', f(4.1)*f(2.1)<9 and f(2.1)/f(.23)<f(3.1)**2)
check('prefix score',all((e(f(.2),True)-1)*f(a)<=f(.2)*f(c) for a,c in [(4,4.5),(8.1,9.2)]) and F(6400,73)>=f(87.5))
check('avoidance',1/(1-f(1.84)/64)<f(1.04) and f(4.5)*f(.4)+f(.04)==f(1.84))
check('retention',F(2,L)+1/e(6*(f(.49)-f(.115)*8/3)**2*24)+1/e(2*(f(.65)-F(2,9))**2*12)<f(.021))
attempt=(1-1/e(f(4.68)*f(.3999)))/e(f(1.04)*f(.04),True)/f(4.68)-f(.4)*f(.021)
check('paths',attempt>f(.164) and 2*(f(.164)-f(.14))**2/f(.4)>f(.002))
check('launches', F(1,3)-F(1,n0)-f(6.4)/64>f(.23) and f(1.88)*6+f(9.2)*18+f(27.6)/(L*64)<180 and 20-180*(e(f(.1),True)-1)>1)
check('distinct hits',1/e(f(.115)*f(5.99))<f(.503) and 2*(f(.56)-f(.503))**2*f(.1399)>f(.0009))
check('small basins',(f(.35)*f(.16)-(e(f(.35),True)-1)*F(5*201,9000))*f(.1399)>f(.0012))
check('long cycles',e(f(9.2))**2>16**2*34*L and 3*e(1,True)*f(11.2)/110<f(.84) and e(f(.17),True)*f(.84)<1)
check('survivors',f(.28)*f(.1399)-f(.011)>F(1,36) and F(3,36*8)>=F(1,100))
check('failure envelope',min(f(.002),f(.0012),f(.011)*f(.17),f(.18)/36)*100>=f(.12) and 1+7*f(1.01)/e(3)<4)
check('grid',4/e(9)/(1-1/e(F(9,7)))<f(.001))
C=2*10**12
check('coarse scale',F(C,6400**3)>7 and 1/e(10)+F(4,n0**3)<f(.001) and F(72*1000**3,C**2)<f(.001))
K=3*24*9000
check('cost',K*125**3<127*10**10)
check('scale expectation',F(5,4)**3/e(F(9,7))<f(.55) and 4*F(5,4)**3/e(9)/f(.45)<f(.01))
check('residual',121*(4+4*6400**6/e(9))<(7*10**10)**2 and f(1.01)*127*10**10+7*10**10<C)
check('uniform tilt base', F(1,15)-F(2,432)>2*F(1,34))
check('historical reserve: local threshold 1/16', F(1,2)**2==F(4,16))
coeff=[F(1,1000-j) for j in range(1,122)]+[F(1,276)]+[F(2,1000)]*61
M,V,b=f(.25467),f(.000395),F(1,276)
check('random path',sum(coeff)<M and sum(c*c for c in coeff)<V and max(coeff)==b)
for x,y in [(3,.315),(6,.346)]:
    check('price tail '+str(x),f(y)>M+b*x and (f(y)-M-b*x)**2>2*V*x)
check('joint risk', 1/e(3)<f(.05) and f(.095)/2+f(.095)**2/8000+1/e(6)<f(.05))
def J(x):
    assert 0<=x<1
    return 1+x/2+x*x/(3*(1-x))
def W(n,m,a,r):
    z=m+F(r-1,2)
    H=n-m-r+F(5,2)
    return z/n*J(2*r*z/n)+(z-1)/H*J(F(a,H))*J(r*(z-1)/(H-a))
for a,x,top in [(180,3,.261),(226,6,.276)]:
    check('rectangles '+str(a),W(1000,100,a,1)+F(x,a)<f(top))
def bound(y,r,alpha):
    v=1+(r+1)*y/2;w=v-y
    d=1-y-(r-1)*y*y/2
    return v*J(2*r*y*v)+w/d*J(alpha/d)*J(r*y*w/(d-alpha))
for y,r,alpha,top in [(.026,2,.30,2.4),(.04,2,.30,2.54),(.17,1,.25,3.25)]:
    check('chord '+str(y),bound(f(y),r,f(alpha))<f(top) and r*(f(alpha)-f(y)**2)>f(.596 if r==2 else .22))
def tail(b,c):
    return (2+1/(e(f(c))-1))/e(f(b))
for s,C,u,v in [(1500,3950,5.38,16),(1000,2800,6.4,6.7)]:
    z=F(25819 if s==1500 else 31622,1000000)
    B=lambda y: f(2.4)+10*max(0,y-f(.026))
    check('start '+str(s),z*z*s<1 and f(.596)*(C*z-B(z)/z)>f(u) and f(.22)*(C*f(.04)-f(3.25)/f(.04))>f(v))
    check('slopes '+str(s), f(.596)*(F(3*C,s)-f(2.54)-f(.4))>f(2.9) and f(.22)*(3*C*f(.04)**2-f(3.25))>2)
    check('simultaneous '+str(s), (C*f(.17)-f(7.8)/f(.17)**2)/8>24 and tail(u,2.9)+tail(v,2)+1/e(24)<f(.01))
# Integral lower sum via a common-denominator downward rounding.
right=0
for i in range(1,501):
    v=F(16*i,1500)
    right+=int(10**7*v/(e(v,True)-1))
check('renewal integral',4*right>500*12*10**6)
check('basin law', F(4,3)*(4*15+F(225,2))==230 and 1/e(6-230*f(.015))<f(.08) and f(1.2)*f(.92)>f(1.09))
beta=sum(1-F(i,16)**2 for i in range(1,17))/16
check('eligibility',beta>f(.634) and f(.0148)*f(.36)*beta>f(.0033))
check('historical reserve: exits 3700',f(.508)*f(1.09)>f(.55) and f(2.01)/(f(.0033)*f(.55)**3)<3700)
print(N,'targeted rational checks')
