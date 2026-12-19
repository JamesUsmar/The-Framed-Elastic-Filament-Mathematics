"""Exact arithmetic for the two signs of winding in Theorem 4.4. Python >=3.10.
No use of the previous review's interpolator, comparison logs or solver outputs.
A linear factor [a,b] represents a*s+b*t on s+t=1. Work in integers.
"""
import json, hashlib, sys
from fractions import Fraction as F
from pathlib import Path
from math import factorial
from collections import defaultdict

BASE=Path(__file__).resolve().parent
FILE=BASE/'path.json'
EXPECTED='cc314914f0514ac169a8dab9568e139449c0837d93caef2df3f08d22161b84a7'

def check(ok, why):
    if not ok:
        raise ArithmeticError(why)

def scalars():
    # pi/4=atan(1/2)+atan(1/3). Each truncated alternating sum encloses on one side.
    def trig(n):
        return 4*sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(n) for k in (2,3))
    pi0,pi1=F('3.14159265'),F('3.14159266')
    check(pi0 < trig(24) < trig(25) < pi1,'pi enclosure')
    root=F('3.16227766')
    check(0<root and root*root<10,'root')
    def H(L):
        x=3*root*L/4
        E=sum(x**k/factorial(k) for k in range(41))
        return 4*root*(E-1)/(3*(E+1))
    def G(L):
        check(0<L<2*pi0,'geometry domain')
        return (2*pi0-L)**2/(2*L)
    b=F(21,4)
    bounds=[G(2),G(b)+H(2),H(b)]
    for h,l in zip(bounds,('4.58','4.24','4.21633')):
        check(h>F(l),'arclength enclosure')
    a,b=F('1.40063171'),F('1.40063172')
    check(1<a<b and (a*a-1)**2<F(37,40)<(b*b-1)**2,'R1')
    check(F('1.4')<a<b<F('1.401') and F('.987')**2<1-1/(20*a*a),'join box')
    check(F('1.401')+2/F('1.4')+10*F('1.401')*(1-F('.987')**2)**2 < F('2.84'),'join')
    lo=a+2/b-1/(40*a**3)
    hi=b+2/a-1/(40*b**3)
    gap=(hi-2)*pi1
    check(gap<F('2.574411') and min(bounds)-gap>F('1.6419'),'lower')
    check(F('2.84')<F('3.59855965') and (F('3.59855965')-lo)*pi1<F('2.447613'),'upper')
    return dict(length_floors=list(map(float,bounds)),gap_ceiling=float(gap),
                lower=float(min(bounds)-gap),upper=float((F('3.59855965')-lo)*pi1))

def plus(*rows):
    return [sum(row[j] for row in rows) for j in range(len(rows[0]))]

def scale(c,a):
    return [c*x for x in a]

def prod(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out

def sq(a):
    return prod(a,a)

def edge(left,right,D,A,sign=1,drop_tail=False):
    # S=D(s+t), N=SR, C_n=S c_n.  Compute the homogeneous gap of degree six.
    c=defaultdict(lambda:[0,0])
    for i,v in enumerate((left,right)):
        for n,x in enumerate(v['coeff'],v['first']):
            c[sign*n][i]=x
    N=[left['radius'],right['radius']]
    S2=sq([D,D])
    K=plus(*(scale(n*n,sq(x)) for n,x in c.items()))
    corr=defaultdict(lambda:[0]*3)
    for j,x in c.items():
        for k,y in c.items():
            if not drop_tail or abs(j-k)<=30:
                corr[j-k]=plus(corr[j-k],prod(x,y))
    corr[0]=plus(corr[0],scale(-1,S2))
    V=plus(*(sq(t) for t in corr.values()))
    linear=plus(prod([A,A],N),scale(-1,sq(N)),scale(-1,S2),scale(-1,K))
    return plus(prod(sq(S2),linear),scale(-10,prod(sq(N),V)))

def load():
    buf=FILE.read_bytes()
    check(hashlib.sha256(buf).hexdigest()==EXPECTED,'wrong fixed path bytes')
    data=json.loads(buf)
    D,A,v=data['D'],data['A'],data['vertices']
    check((D,A,len(v))==(10**8,359855965,5),'header')
    check(v[0]==dict(radius=140000000,first=1,coeff=[D]),'initial vertex')
    check(v[-1]==dict(radius=D,first=0,coeff=[-D]),'final vertex')
    for x in v:
        check(x['radius']>0 and -30<=x['first']<=x['first']+len(x['coeff'])-1<=30,'domain')
        check(all(type(val)==int for val in (x['radius'],x['first'],*x['coeff'])),'integer data')
    return D,A,v

def main():
    D,A,v=load()
    vals=[edge(x,y,D,A) for x,y in zip(v,v[1:])]
    check(all(len(p)==7 and min(p)>0 for p in vals),'polynomial not certified')
    check(vals==[edge(x,y,D,A,-1) for x,y in zip(v,v[1:])],'opposite winding')
    check(all(p[-1]==q[0] for p,q in zip(vals,vals[1:])),'disconnected vertices')
    # Exact zero on edge 3 at phi=0. z=t/s.
    z=-F(sum(v[2]['coeff']),sum(v[3]['coeff']))
    check(z==F('0.15249521') and z>0,'zero event')
    check(edge(v[1],v[2],D,A-4)[-1]<0,'too low a ceiling should fail at vertex 2')
    check(edge(v[1],v[2],D,A,drop_tail=True)!=vals[1],'missing correlations undetected')
    # The straight line from vertex 0 to 4 is a counterexample to checking only endpoints.
    short=edge(v[0],v[4],D,A)
    check(min(short[0],short[-1])>0 and sum(short)<0,'shortcut midpoint')
    print(json.dumps(dict(python=sys.version.split()[0],status='PASS',sha256=EXPECTED,
        scalar_enclosures_for_display=scalars(),coefficients_ascending_t=vals,
        min_per_edge=[min(p) for p in vals],zero_ratio=str(z),
        mutations_detected=['cap reduced by 4e-8','correlation tail removed','endpoint-only shortcut']),indent=2))

if __name__=='__main__':
    main()
