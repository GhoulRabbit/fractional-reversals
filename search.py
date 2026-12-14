"""Optional floating-point search. No numerical optimizer is used by verify.py."""
import numpy as np
from pathlib import Path
from scipy.optimize import minimize
from scipy.fft import rfft, irfft, next_fast_len
def objective(n,alpha=.75):
    k=np.arange(n+1)
    D=np.r_[1.,np.diff(k.astype(np.longdouble)**(1+alpha),2)].astype(float)*n**(-alpha)/(alpha*(1+alpha))
    m=next_fast_len(2*n)
    R=rfft(D,n=m)
    def K(x):
        return irfft(R*rfft(x,n=m),n=m)[:n]
    def apply(arr,detail=False):
        a,b,p=arr.reshape(3,-1)
        q=1-p
        L=p@(a*a)
        S=q@(b*b)
        if min(L,S)<=1e-18:
            return 0.,np.zeros_like(arr)
        r=(L/S)**.5
        b=b*r
        u=p*a*a-q*b*b
        x=p*a-q*b
        U=K(x)
        X=K(u[::-1])[::-1]
        G=u@U
        A=p@(a**4)+q@(b**4)
        B=2*L
        H=.5/np.sqrt(A*B)
        if detail:return G*H,np.stack([a,b,p,u,x,U,X]),A/B
        T=.5*G/A
        db=q*(-2*b*U-X-4*b**3*T)
        F=(db@b)/(2*L)
        W=F-G/B
        da=p*(2*a*U+X-4*a**3*T+2*W*a)
        dp=(a*a+b*b)*U+(a+b)*X-(a**4-b**4)*T+a*a*W+b*b*F
        return G*H,H*np.concatenate([da,(db-2*F*q*b)*r,dp])
    return apply
def solve(n,init=None,phi=.88,its=500):
    fn=objective(n)
    if init is None:
        t=(np.arange(n)+.5)/n
        arr=np.r_[(.75-.4*t),1.65-.4*t,np.where(t<phi,.99,.01)]
    else:
        arr=init
    r=minimize(fn,arr,jac=True,method='L-BFGS-B',bounds=[(.001,6.)]*(2*n)+[(0.,1.)]*n,
       options={'ftol':2e-15,'gtol':2e-12,'maxcor':12,'maxiter':its})
    val,M,q=fn(r.x,True)
    a,b,p,u,x,U,X=M
    M[:2]/=q**.5
    print(n,val,r.nit,r.message,((p<1)&(p>0)).sum(),np.count_nonzero(np.diff(np.sign(u))),flush=True)
    return M
if __name__=='__main__':
    n=32
    M=solve(n)
    while n<4096:
        n*=2
        M=solve(n,np.repeat(M[:3],2,axis=1).ravel(),its=1100)
    scaled=np.rint(M[:3].T*10**8).astype(np.int64)
    out=Path('trial.csv')
    with out.open('x',encoding='ascii',newline='') as stream:
        stream.write('a,b,p\n')
        for a,b,p in scaled:
            stream.write(f'{a},{b},{p}\n')
    print('Trial only. Run python -I verify.py trial.csv to assess the bounds.')
