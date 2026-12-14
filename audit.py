"""Re-evaluate costs, compare matched inventories, and produce plot coordinates.
Run with no arguments to check, or with one directory argument to write the figure and table.
The bundled CSV contains model inputs. No network calls or numerical packages.
"""
from csv import DictReader
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from sys import argv

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

Q=10**24
S=10**8
K=4096
def display(v,d=12):
    return ('-' if v<0 else '')+str(abs(v)//10**d)+'.'+str(abs(v)%10**d).zfill(d)
def show(v,d=12):
    return '['+display(v[0]*10**d//1,d)+', '+display(-((-v[1])*10**d//1),d)+']'

def read():
    with Path(__file__).with_name('cells.csv').open(encoding='ascii') as stream:
        table=[tuple(int(row[c]) for c in ('a','b','p')) for row in DictReader(stream)]
    assert len(table)==K
    a,b,p=zip(*table)
    pp=[F(k,S) for k in p]
    j=4006  # The same balancing cell as verify.py, counted from zero.
    v=sum(t*x*x-(1-t)*y*y for t,x,y in zip(pp,a,b))
    pp[j]-=v/(a[j]**2+b[j]**2)
    assert 0<pp[j]<1
    R=pp[j].denominator*S
    weights=[int(w*R) for w in pp]
    assert all(w==F(q,R) for w,q in zip(pp,weights))
    return a,b,weights,R

def corr(u,x):
    # Extract lagged sums from a polynomial product in base 256**width.
    # Both input arrays are shifted nonnegative. Remove the offsets at each lag.
    n=len(u)
    A=max(0,-min(u))
    B=max(0,-min(x))
    ua=[v+A for v in u]
    xb=[w+B for w in x]
    width=max(1,(n*max(ua)*max(xb)).bit_length()+7 >> 3)
    def poly(seq):
        return int.from_bytes(b''.join(t.to_bytes(width,'little') for t in seq),'little')
    raw=(poly(ua)*poly(reversed(xb))).to_bytes((2*n-1)*width,'little')
    su,sx=sum(u),sum(x)
    result=[]
    for k in range(n):
        j=(n-1+k)*width
        total=int.from_bytes(raw[j:j+width],'little')
        result.append(total-su*B-sx*A-A*B*(n-k))
        su-=u[k]
        sx-=x[n-1-k]
    for k in {0,1,3,n//4,n//2,n-1}:
        assert result[k]==sum(t*w for t,w in zip(u[k:],x))
    return result

def value(u,du,x=None,dx=None):
    # u/du and x/dx hold actual means. If x is omitted, generate the signed
    # square root of u/du with uniform error <= 1/Q.
    n=len(u)
    assert sum(u)==0 and n==isqrt(isqrt(n))**4
    deterministic=x is None
    if deterministic:
        x=[(1 if v>=0 else -1)*isqrt(abs(v)*Q*Q//du) for v in u]
        dx=Q
    dots=corr(u,x)
    powers=[isqrt(isqrt(Q**4*k**7)) for k in range(n+1)]
    weights=[Q]+[powers[k+1]+powers[k-1]-2*powers[k] for k in range(1,n)]
    z=-sum(c*d for c,d in zip(dots,weights))
    e=4*sum(map(abs,dots))
    mult=F(16,21*(isqrt(isqrt(n))**7)*du*dx*Q)
    # At most this much extra error in P from rounding the input x.
    e2=F(16*max(map(abs,u)),21*du*Q) if deterministic else 0
    return (z-e)*mult-e2,(z+e)*mult+e2

def quotient(P,AB):
    assert P[0]>0 and AB>0
    t=isqrt(AB.numerator*Q**2//AB.denominator)
    return P[0]*Q/(2*t+2),P[1]*Q/(2*t)

def test(n,a,b,weights,R):
    # Midpoint convention, chronological cumulative rounding, exact balance.
    partial=R//2
    u=[]
    for i in range(n):
        j=(2*i+1)*K//(2*n)
        take,partial=divmod(partial+weights[j],R)
        u.append(a[j]**2 if take else -b[j]**2)
    buy=sum(t for t in u if t>0)
    sell=-sum(t for t in u if t<0)
    u=[v*sell if v>=0 else v*buy for v in u]
    den=sell*S*S
    A=F(sum(t*t for t in u),n*den**2)
    B=F(sum(map(abs,u)),n*den)
    P=value(u,den)
    flips=sum(v*w<0 for v,w in zip(u,u[1:]))
    val=show(quotient(P,A*B))
    print('grid, reversals, quotient:',n,flips,val)
    lo,hi=val[1:-1].split(', ')
    return f'{n:,} & {flips:,} & {lo} & {hi}'+r'\\'

def points(arr,den):
    return ' '.join(f'({(i+.5)/K:.7f},{arr[i]/den:.7f})'
      for i in sorted(set(range(0,K,16))|set(range(0,96,3))|set(range(4000,K,3))|
                      {2506,2507,2701,2702,3543,3544,4057,4058,4095}))

def main():
    a,b,p,R=read()
    U=[t*y*y-(R-t)*z*z for t,y,z in zip(p,a,b)]
    X=[t*y-(R-t)*z for t,y,z in zip(p,a,b)]
    A=F(sum(t*y**4+(R-t)*z**4 for t,y,z in zip(p,a,b)),K*R*S**4)
    B=F(sum(t*y*y+(R-t)*z*z for t,y,z in zip(p,a,b)),K*R*S**2)
    assert all(t>0 for t in U[:2702]) and all(t<0 for t in U[2702:])
    assert all(t>0 for t in X[:3544]) and all(t<0 for t in X[3544:])
    print('net sells with positive mean input:',sum(v<0<q for v,q in zip(U,X)))
    print('mixed cells:',sum(0<t<R for t in p))
    P=value(U,R*S*S,X,R*S)
    print('profit with local mixtures:',show(P))
    print('quotient with local mixtures:',show(quotient(P,A*B),15))
    assert quotient(P,A*B)[0]>F(2426354,10**8)
    P0=value(U,R*S*S)
    print('profit with one rate and identical inventory:',show(P0))
    assert P0[1]<0<P[0]
    lines=[test(n,a,b,p,R) for n in (256,4096,65536)]
    if len(argv)>1:
        out=Path(argv[1])
        out.mkdir(parents=True,exist_ok=True)
        (out/'grid.tex').write_bytes(('\\newcommand{\\gridrows}{%\n'+'\n'.join(lines)+'%\n}\n').encode('ascii'))
        code='% Drawn from cells.csv by audit.py\n'
        code+='\\draw[line width=.8pt] plot coordinates {'+points(U,R*S*S)+'};\n'
        code+='\\draw[line width=.8pt,dashed] plot coordinates {'+points(X,R*S)+'};\n'
        (out/'moments.tex').write_bytes(code.encode('ascii'))
if __name__=='__main__':
    main()