"""Two local pricing constants for alpha=3/4. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import isqrt, gcd
from pathlib import Path
from sys import argv

if not __debug__:
    raise RuntimeError("Run without -O")

D = 10**23
N = 2**18
CASES = [(1,2),(2,5),(3,8),(1,3),(3,10),(1,4),(1,8)]


def root(y):
    """Return a rounded-down fourth root of a nonnegative integer."""
    a = isqrt(isqrt(y))
    assert a**4 <= y < (a+1)**4
    return a


def weights():
    # Each k^(7/4) lies between a[k]/D and (a[k]+1)/D.
    a = [root(k**7 * D**4) for k in range(N+3)]
    def w(j):
        return 16*(a[abs(j-1)] - 2*a[j] + a[j+1])
    # W_j equals w(j)/(21 D) to within 32/(21 D).
    mid = [w(j-1)-2*w(j)+w(j+1) for j in range(1,N+1)]
    assert all(v>128 for v in mid[1:])
    # The omitted second differences sum to W_N - W_(N+1).
    tail = w(N)-w(N+1)+64
    assert tail>0
    return mid, tail


def blocks(bits):
    m, k = len(bits), sum(bits)
    out = []
    for j in range(m):
        out.append(sum((m*sum(bits[(i+h)%m] for h in range(j))-k*j)**2
                       for i in range(m)))
    return out  # multiply S_j by m^3


def evaluate(bits,mid,tail):
    counts=blocks(bits)
    m=len(bits)
    tot=[0]*m
    for j,w in enumerate(mid,1):
        tot[j%m]+=w
    x=sum(a*b for a,b in zip(tot,counts))
    err=N*128*max(counts)
    den=42*D*m**3
    return F(x-err,den), F(x+err+tail*max(counts),den)


def row(k,m,mid,tail):
    assert 0<k<m and gcd(k,m)==1
    regular=[(i+1)*k//m-i*k//m for i in range(m)]
    assert blocks(regular)==[m*((j*k)%m)*(m-(j*k)%m) for j in range(m)]
    clock=evaluate(regular,mid,tail)
    wave=evaluate([1]*k+[0]*(m-k),mid,tail)
    h=root(8*D**4//m**3)
    assert h**4*m**3<=8*D**4<(h+1)**4*m**3
    free=(wave[0]*h/D,wave[1]*(h+1)/D)
    assert min(free)>0
    if k==1:
        assert wave==clock
    else:
        assert clock[1]<wave[0]
    if k==1 and m==2:
        assert free[0]<=clock[1] and clock[0]<=free[1]
    else:
        assert free[1]<clock[0]
    return free,clock,wave


def number(x):
    scaled=x*10**9
    z=int(scaled)
    return f'{z//10**9}.{z%10**9:09d}'


def table_entry(interval):
    lo,hi=interval
    a=int(lo*10**5+F(1,2))
    assert F(2*a-1,200000)<lo<=hi<F(2*a+1,200000)
    return f'{a//100000}.{a%100000:05d}'


def main():
    mid,tail=weights()
    print(f'alpha=3/4, lags through {N}, integer scale {D}')
    print('p | freely timed | clock | one positive run per denominator')
    lines=[]
    for k,m in CASES:
        v=row(k,m,mid,tail)
        print(f'{k}/{m} | '+' | '.join(f'[{number(u)}, {number(v+F(1,10**9))}]'
                                       for u,v in v))
        lines.append(f'{k}/{m} & '+' & '.join(map(table_entry,v))+r'\\')
    if len(argv)>1:
        out=Path(argv[1])
        out.mkdir(exist_ok=True,parents=True)
        (out/'localrows.tex').write_bytes(('\\newcommand{\\localrows}{%\n'+'\n'.join(lines)+'%\n}\n').encode('ascii'))


if __name__=='__main__':
    main()
