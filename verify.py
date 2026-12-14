"""Integer certificate for the bounds in the text. Requires only Python 3.10+."""
from csv import DictReader
from math import isqrt
from pathlib import Path
from sys import argv

if not __debug__:
    raise RuntimeError("Run without -O")

S = 10**8
P = 10**38

def up(num, den):
    assert den > 0
    return -((-num)//den)

def show(x, digits=15):
    return f'{x//10**digits}.{x%10**digits:0{digits}d}'

class I:
    """Closed intervals with endpoints in P^{-1} Z."""
    def __init__(self, x, y=None):
        self.a, self.b = (P*x,P*x) if y is None else (x,y)
        assert type(self.a) is int and type(self.b) is int and self.a <= self.b

    def __neg__(self):
        return I(-self.b,-self.a)

    def __add__(self, v):
        v = as_i(v)
        return I(self.a+v.a,self.b+v.b)
    __radd__ = __add__

    def __sub__(self, v):
        return self+(-v)

    def __rsub__(self, v):
        return v+(-self)

    def __mul__(self, v):
        v = as_i(v)
        products = (self.a*v.a,self.b*v.b,self.a*v.b,self.b*v.a)
        return I(min(products)//P,up(max(products),P))
    __rmul__ = __mul__

    def __pow__(self,n):
        assert type(n) is int and n>=1
        if n==1:
            return self
        return self*(self**(n-1))

    def __truediv__(self, v):
        v = as_i(v)
        assert v.a > 0
        return self*I(P*P//v.b,up(P*P,v.a))

    def __rtruediv__(self, v):
        return as_i(v)/self

    def root(self):
        assert self.a >= 0
        return I(isqrt(self.a*P),isqrt(self.b*P)+1)

    def __str__(self):
        return '['+show(self.a*10**15//P)+', '+show(up(self.b*10**15,P))+']'

def as_i(x):
    return x if isinstance(x,I) else I(x)

def permanent():
    # Evaluate Q(z) on all boxes that can contain an interior maximum.
    todo = [(P//10,268*P//1000)]
    roots = []
    steps = 0
    while todo:
        lo,hi = todo.pop()
        z = I(lo,hi)
        steps += 1
        d = z*(1-z+z**2)
        ell = (1+z*z)*(1-4*z+z*z)/(2*z)
        if ell.b<0:
            continue
        ell = I(max(0,ell.a),ell.b)
        w = d.root().root()
        r = (2*d/(ell+(ell*ell+12*d).root())).root()
        def diff(fn):
            return fn(z)-fn(r)-fn(I(1))+fn(w)
        Q = diff(lambda t: 2*d/(3*t**3)-2*t+12*t**5/(5*d))
        if Q.a>0 or Q.b<0:
            continue
        if hi-lo<=P//10**19:
            E = diff(lambda t: 4*d/(3*t**3)-8*t+12*t**5/(5*d))
            assert E.a>0
            roots.append((z,ell.root()/E))
        else:
            mid=(hi+lo)//2
            todo.extend([(lo,mid),(mid,hi)])
    assert roots
    x = I(min(z.a for z,s in roots),max(z.b for z,s in roots))
    val = I(min(s.a for z,s in roots),max(s.b for z,s in roots))
    assert 48452410683*P < val.a*10**12 <= val.b*10**12 < 48452410684*P
    # One interior test point beats the range z<=1/10.
    z=I(21)/100
    d=z*(1-z+z*z)
    ell=(1+z*z)*(1-4*z+z*z)/(2*z)
    w=d.root().root()
    r=(2*d/(ell+(ell*ell+12*d).root())).root()
    E=diff(lambda t: 4*d/(3*t**3)-8*t+12*t**5/(5*d))
    assert (ell.root()/E).a*1000 > 48*P
    z=I(1)/10
    assert (z*(1-z+z*z)/(((1+z*z)*(1-4*z+z*z)/(2*z))**2)).b*100<P
    print('z at maximum:',x)
    print('open permanent coefficient:',val)
    print('interval boxes visited and retained:',steps,len(roots))
    c = 4*I(2).root().root()/3-1
    tr = I(40562869285)/10**12+c*val
    assert tr.b*10**10 < P*689370609
    print('upper bound, inserting Ritter Proposition 3:',tr)
    print('upper bound, using the open result twice:',(1+c)*val)

def raw(path):
    with path.open(encoding='ascii',newline='') as file:
        rows=[tuple(map(int,(row['a'],row['b'],row['p']))) for row in DictReader(file)]
    assert len(rows)==4096
    assert all(a>0 and b>0 and 0<=p<=S for a,b,p in rows)
    return rows

def repair(rows):
    net=sum(p*a*a-(S-p)*b*b for a,b,p in rows)
    j=max(range(len(rows)),key=lambda i:min(rows[i][2],S-rows[i][2])*
          (rows[i][0]**2+rows[i][1]**2))
    den=rows[j][0]**2+rows[j][1]**2
    print('adjustment: cell (one based), numerator, denominator', j+1,-net,S*den)
    assert abs(net)*10**6 < S*den
    R=S*den
    U,X=[],[]
    A=B=0
    for i,(a,b,p) in enumerate(rows):
        p=p*den-(net if i==j else 0)
        assert 0<=p<=R
        q=R-p
        U.append(p*a*a-q*b*b)
        X.append(p*a-q*b)
        A+=p*a**4+q*b**4
        B+=p*a*a+q*b*b
    assert sum(U)==0 and A>0 and B>0
    return U,X,A,B,R

def compress(arr,g):
    return [sum(arr[i:i+g]) for i in range(0,len(arr),g)]

def fixed_lag(U,X):
    return [sum(u*x for u,x in zip(U[k:],X)) for k in range(len(U))]

def ratio(U,X,A,B,R,g):
    # Coarsening groups of g cells keeps raw moment sums, with cell denominator gR.
    u,x = compress(U,g),compress(X,g)
    n=len(u)
    assert isqrt(isqrt(n))**4==n
    d=fixed_lag(u,x)
    # Instead of rounding second differences, first collect equal radicals.
    d.extend((0,0))
    low=high=0
    for j in range(1,n+1):
        c=d[j-1]-2*d[j]+d[j+1]
        t=isqrt(isqrt(j**7*P**4))
        assert t**4<=j**7*P**4<(t+1)**4
        low+=c*t+min(0,c)
        high+=c*t+max(0,c)
    assert low<=high<0
    r=isqrt(A*B*P**2)
    w=21*g*R*isqrt(isqrt(n))**3
    return I((-8*high*P)//(w*(r+1)),up(-8*low*P,w*r))

def main(path):
    permanent()
    table=raw(path)
    data=repair(table)
    for g in (256,16,1):
        result=ratio(*data,g)
        print(4096//g,'cells, certified quotient',result)
    assert result.a*10**8 > P*2426354
    if len(argv)==1:
        assert 24263548050024*P < result.a*10**15 <= result.b*10**15 < 24263548050025*P
    print('All integer tests passed.')

if __name__=='__main__':
    main(Path(argv[1]) if len(argv)>1 else Path(__file__).with_name('cells.csv'))
