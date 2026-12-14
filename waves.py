"""Check the cell calculations by Fourier series and short exhaustive tests.

The floating-point results are cross-checks. localcost.py proves the rounding.
Python 3.10+, standard library, assertions enabled. No network calls.
"""
from cmath import exp
from functools import lru_cache
from itertools import product
from math import cos, fsum, gamma, pi
from pathlib import Path
from sys import argv

if not __debug__:
    raise RuntimeError("Run without -O")

ALPHA = 0.75
SHARES = [(1,2),(2,5),(3,8),(1,3),(3,10),(1,4),(1,8)]
K = 8192


@lru_cache(None)
def series(j,m):
    # Sum (j+im)^(-2-alpha), i>=0. Replace the tail by a midpoint integral.
    s = 2+ALPHA
    main = fsum((j+i*m)**(-s) for i in range(K))
    return main + (j+(K-0.5)*m)**(1-s)/(m*(s-1))


@lru_cache(None)
def rows(m):
    # j=m,2m,... give zero. The jump transform is periodic in frequency.
    return [([exp(-2j*pi*k*j/m)/(2*pi) for k in range(m)],series(j,m))
            for j in range(1,m)]


def energy(bits,period):
    m=len(bits)
    delta=[b-bits[i-1] for i,b in enumerate(bits)]
    def summand(roots,weight):
        return abs(sum(d*x for d,x in zip(delta,roots)))**2 * weight
    return (2*gamma(ALPHA)*cos(pi*ALPHA/2)*(period/(2*pi))**ALPHA
            *fsum(summand(row,w) for row,w in rows(m)))


def even(k,m):
    return tuple(((i+1)*k)//m-(i*k)//m for i in range(m))


def turn(bits):
    return sum(v!=bits[i-1] for i,v in enumerate(bits))


def test_words():
    total=0
    for m in range(2,13):
        ref=[energy(even(k,m),m) for k in range(m+1)]
        sq=[energy((1,)*k+(0,)*(m-k),2) for k in range(m+1)]
        for bits in product((0,1),repeat=m):
            k=sum(bits)
            if k==0 or k==m:
                continue
            e=energy(bits,m)
            assert e+1e-11 >= ref[k]
            # Every period of length m contains turn(bits) reversals.
            lower=sq[k]*(m/turn(bits))**ALPHA
            assert e+1e-11 >= lower
            balanced=all(abs(m*sum((bits*2)[i:i+j])-j*k)<m
                         for j in range(1,m) for i in range(m))
            assert (abs(e-ref[k])<1e-11)==balanced
            total+=1
    print(f'Nonconstant binary cycles tested, with labelled origin: {total}')


def plot(out):
    m=240
    traces={'clock':[],'free':[]}
    def wave(k):
        s=0.
        for j in range(1,m):
            # Fourier coefficient of the centered indicator of [0,k/m).
            v=abs(1.0-exp(2j*pi*j*k/m))/(2*pi)
            s+=v*v*series(j,m)
        return (2*gamma(ALPHA)*cos(pi*ALPHA/2)*(1/pi)**ALPHA)*s
    for k in range(m//2+1):
        c=energy(even(k,m),m)
        f=wave(k)
        assert c+1e-10>=f and 0<=f<.055 and 0<=c<.055
        for name,value in [('clock',c),('free',f)]:
            traces[name].append(f'({k/m:.7f},{value:.7f})')
    path=Path(out)
    path.mkdir(exist_ok=True,parents=True)
    source=''
    for name,line in [('clock','solid'),('free','dashed')]:
        source+=r'\draw[line width=.86pt,'+line+'] plot coordinates {\n'
        source+='\n'.join(traces[name])+'\n};\n'
    (path/'localplot.tex').write_bytes(source.encode('ascii'))


def main():
    checks=Path(__file__).with_name('localcost.txt')
    lines=checks.read_text(encoding='ascii').splitlines()
    assert len(lines)==len(SHARES)+2
    print('Fourier cross-check: p, free, clock, single run')
    for (k,m),line in zip(SHARES,lines[2:]):
        single=(1,)*k+(0,)*(m-k)
        values=(energy(single,2),energy(even(k,m),m),energy(single,m))
        parts=line.split(' | ')
        assert parts[0]==f'{k}/{m}' and len(parts)==4
        for v,bounds in zip(values,parts[1:]):
            a,b=map(float,bounds.strip('[]').split(', '))
            assert a<v<b
        print(parts[0],*(f'{x:.10f}' for x in values))
    test_words()
    if len(argv)>1:
        plot(argv[1])


if __name__=='__main__':
    main()
