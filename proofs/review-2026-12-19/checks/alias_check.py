"""Independent upper certificate by constant terms in an exact cyclic polynomial ring.
No floats, no sample angles. Reads the supplied rational field coefficients.
"""
from pathlib import Path
import json
from sympy import symbols, interpolate, Poly, ZZ

def cyclic(a,b,N):
    out=[0]*N
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                out[(i+j)%N]+=x*y
    return out

def gap(data,edge,z,N):
    # s=1, t=z. Work modulo X**N-1, averaging exponents exactly.
    D=data['D']*(1+z)
    field=[0]*N
    deriv=[0]*N
    R=0
    for i,weight in [(edge,1),(edge+1,z)]:
        v=data['vertices'][i]
        R+=weight*v['radius']
        for n,c in enumerate(v['coeff'],v['first']):
            field[n%N]+=weight*c
            deriv[n%N]+=weight*c*n
    def mean_square(f):
        return cyclic(f,[f[-i] for i in range(N)],N)[0]
    # |psi|^4 = |psi^2|^2. Highest exponent in the expanded product is 120.
    V=mean_square(cyclic(field,field,N))-2*D**2*mean_square(field)+D**4
    return (data['A']*(1+z)*R-D**2-R**2-mean_square(deriv))*D**4 -10*R**2*V

def main():
    p=Path(__file__).resolve().parent
    data=json.loads((p/'path.json').read_text())
    z=symbols('z')
    result=[]
    for e in range(4):
        # Degree at most six follows by counting factors, not by fitting the data.
        pts=[(j,gap(data,e,j,127)) for j in (0,1,2,4,7,9,13)]
        poly=Poly(interpolate(pts,z),z,domain=ZZ)
        seq=list(map(int,reversed(poly.all_coeffs())))
        if len(seq)!=7 or min(seq)<=0:
            raise ValueError('failed strict positivity')
        if any(poly.eval(j)!=gap(data,e,j,121) for j in (3,5,11,20)):
            raise ValueError('121- and 127-point projections disagree')
        result.append(seq)
    if gap(data,1,1,120)==gap(data,1,1,121):
        raise ValueError('undersampled control failed')
    print(json.dumps(dict(status="PASS",coefficients_ascending_t=result,
                          control="120 aliases the quartic tail, 121 suffices"),indent=2))
if __name__=='__main__':
    main()
