"""Enclose the normalized ODE integral using only Python integers.
Run without -O. All intervals store endpoints in units of 2**-200.
No floats or third-party libraries. See the coefficient section for proof.
"""
assert __debug__
U = 1 << 200
N, DEG, L, T = 128, 64, 9, 7
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def neg(a):return -a[1],-a[0]
def div(a,n):return a[0]//n,-((-a[1])//n)
def ratio(a,n):return div((a*U,a*U),n)
def coeff(a,b,j):
    # Product coefficient j. Round once after the convolution.
    lo=hi=0
    for i in range(j+1):
        c,d=a[i]; e,f=b[j-i]
        v=(c*e,c*f,d*e,d*f)
        lo+=min(v); hi+=max(v)
    return div((lo,hi),U)
def fmt(pair):
    # Decimal display encloses the full internal interval, including negatives.
    D=10**17
    def show(i):
        return ('-' if i<0 else '')+str(abs(i)//D)+'.'+str(abs(i)%D).zfill(17)
    return '['+show(pair[0]*D//U)+', '+show(-((-pair[1]*D)//U))+']'
rem=-((-U*L*(3*L)**(DEG+1))//(N**DEG*(N-3*L)))
def step(data):
    # t advances by 1/N. Local polynomial variable is N*(t-t0).
    assert max(abs(e) for a in data for e in a)<=L*U
    X,Y,h,k,I=([a] for a in data)
    S=[]
    for j in range(DEG):
        S.append(add(X[j],Y[j]))
        n=N*(j+1)
        X.append(div(neg(h[j]),n))
        Y.append(div(k[j],n))
        h.append(div(sub(X[j],coeff(S,h,j)),n))
        k.append(div(sub(coeff(S,k,j),Y[j]),n))
        I.append(div(coeff(X,Y,j),n))
    out=[]
    for i,v in enumerate((X,Y,h,k,I)):
        if i!=4: # every value on this step is positive
            assert v[0][0]+sum(min(0,a) for a,b in v[1:])-rem>0
        out.append((sum(a for a,b in v)-rem,sum(b for a,b in v)+rem))
    return out
def run(a):
    data=[a]*4+[(0,0)]
    for j in range(T*N):
        data=step(data)
    print('a',fmt(a),'X,Y,h,k,I at 7 (outward decimals)')
    print(' '.join(map(fmt,data)),flush=True)
    return data
if __name__=='__main__':
    a=ratio(7323228047900,10**13); b=ratio(7323228047902,10**13)
    low=run(a); high=run(b)
    assert low[3][1]<a[0] and high[3][0]>U
    # For the true solution Y(7)>1, tail at most X(7).
    assert low[1][0]>U
    assert 37*U < 100*low[3][0] and 100*low[3][1] < 39*U
    assert 148*U < 100*high[3][0] and 100*high[3][1] < 149*U
    for v in (low,high):
        assert 7*U<v[1][0]<=v[1][1]<8*U and 0<v[0][0]<=v[0][1] and 10**12*v[0][1]<U
    lo=low[4][0]; hi=high[4][1]+high[0][1]
    assert 64580128546*U<10**11*lo<=10**11*hi<64580128548*U
    kr=(2*U**3//(9*hi*hi),-((-2*U**3)//(9*lo*lo)))
    print('I enclosure',fmt((lo,hi)),'kappa enclosure',fmt(kr))
    assert 532831235*U<kr[0]*10**9 and kr[1]*10**9<532831236*U
    assert 5328312353995162*U<kr[0]*10**16 and kr[1]*10**16<5328312354118709*U
    print('PASS: 0.5328312353995162 < kappa < 0.5328312354118709')
