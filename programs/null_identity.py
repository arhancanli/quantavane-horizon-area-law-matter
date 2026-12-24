# Floating point. Schwarzschild-de Sitter metric, Lambda = 3, m = .12, coordinates (u,r,theta,phi), ds^2 = -f du^2 - 2 du dr + r^2 dOmega^2.
# A smooth axisymmetric null surface from r_b to r_c, not spherical: rays of energy 1 without motion in phi, k_theta = p(theta_b).
# Tested: Lambda int A dsigma + int |tau|^2 dA dsigma = 4 pi, sigma = affine parameter, 0 on r_b and 1 on r_c. Neither Gauss-Bonnet nor the number 4 pi is put in.
import numpy as np
m=.12; f=lambda r:1-2*m/r-r*r; fp=lambda r:2*m/r**2-2*r
rb,rc=np.sort([x.real for x in np.roots([1,0,-1,2*m]) if x.real>0]); xg,wg=np.polynomial.legendre.leggauss(60); xg=(xg+1)/2; wg=wg/2
def quad(p,r):                      # theta - theta0, affine length, u - u0 along the ray from r_b to r
    p,r=np.broadcast_arrays(np.asarray(p,float),np.asarray(r,float)); z=rb+(r-rb)[...,None]*xg; Q=np.sqrt(1-f(z)*p[...,None]**2/z**2); L=(r-rb)[...,None]*wg
    return p*(L/(z*z*Q)).sum(-1),(L/Q).sum(-1),(L*p[...,None]**2/(z*z*(1+Q)*Q)).sum(-1)
def G(r,X,Y): return -f(r)*X[0]*Y[0]-X[0]*Y[1]-X[1]*Y[0]+r*r*X[2]*Y[2]
def dG(r,X,Y): return -fp(r)*X[0]*Y[0]+2*r*X[2]*Y[2]
def Phi(y,th0,p,u0,lz,sz,N=300):    # rays with parameter y; affine length lz up to the end point, where sigma = sz
    d=lambda q:np.gradient(q,y,axis=-1,edge_order=2)
    k=lambda r:np.array([p*p/(r*r*(1+np.sqrt(1-f(r)*p*p/r**2))),np.sqrt(1-f(r)*p*p/r**2),p/r**2])
    X=np.array([u0,np.full_like(p,rb),th0]); h=1/N; tot=0; tA=0
    def step(X,h):
        F=lambda X:lz*k(X[1]); a=F(X); b=F(X+h/2*a); c=F(X+h/2*b); e=F(X+h*c); return X+h/6*(a+2*b+2*c+e)
    X=step(X,h/2); wy=np.gradient(y); wy[[0,-1]]=(y[1]-y[0])/2
    for j in range(N):
        x=(j+.5)*h; r=X[1]; K=lz/sz*k(r); Wx=d(X); W=Wx-x*d(sz)*K; nW=np.sqrt(np.maximum(G(r,W,W),1e-300)); n=W/nW
        l0=np.array([np.ones_like(r),-f(r)/2,0*r]); l0=l0/(-G(r,l0,K)); b=G(r,l0,n); l=l0-b*n-b*b/2*K
        cov=G(r,l,d(K))+.5*(Wx[1]*dG(r,l,K)+K[1]*dG(r,l,Wx)-l[1]*dG(r,Wx,K)); tau=-cov/nW
        a=r*np.sin(X[2])*nW*sz*h*wy*2*np.pi; tot+=(a*(3+tau**2)).sum(); tA+=3*a.sum(); X=step(X,h)
    return tot,tA
U=lambda y,p:np.concatenate([[0],np.cumsum((p[1:]+p[:-1])/2*np.diff(y))])   # u_b' = p
good=True
def check(name,ok): global good; good&=bool(ok); print('  %-80s %s'%(name,'ok' if ok else 'FAILED'))
F4=4*np.pi; one=lambda y:np.ones_like(y)
y=np.linspace(1e-6,np.pi-1e-6,1601)
for a1,a2 in ((.12,.05),(-.1,.03)):
    p=a1*np.sin(2*y)+a2*np.sin(y); t,L,_=quad(p,rc); check("rays do not cross",np.all(np.diff(y+t)>0))
    r1=Phi(y,y,p,U(y,p),L,one(y)); print("start momentum %.2f sin 2x + %.2f sin x:   Phi/4pi = %.5f   area part %.5f   (expected 1)"%(a1,a2,r1[0]/F4,r1[1]/F4)); check("value 1 within 2e-5",abs(r1[0]/F4-1)<2e-5); check("control: the area part alone is not 1",abs(r1[1]/F4-1)>1e-3)
print("RESULT ALL CHECKS PASSED" if good else "RESULT FAILED")
