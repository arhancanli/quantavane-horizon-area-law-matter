# Floating point. Kerr-de Sitter metric, Lambda = 3. Null surface N from the black hole horizon to the outer horizon, ruled by rays without angular momentum,
# such that each ray joins points with the same area fraction. The area of both horizons is proportional to sin(theta), so the ray from theta_b arrives at theta_c = theta_b.
# Area density on N: theta' sin(theta) sqrt(R)/Xi. Printed: S = (A_b+A_c+sqrt(A_b A_c)) Lambda/(12 pi) and I = Lambda int_0^1 A(sigma) dsigma/(4 pi). Tested: S <= I <= 1.
import numpy as np
good=True
def run(m,a,n=241,N=400):
    global good
    X=1+a*a; D=np.poly1d([-1,0,1-a*a,-2*m,a*a]); rt=np.sort(D.roots[abs(D.roots.imag)<1e-9].real); rb,rc=rt[-2],rt[-1]
    tb=np.linspace(0,np.pi,n)[1:-1]; r=np.linspace(rb,rc,2*N+1); h=2*(r[1]-r[0]); Dr=np.clip(D(r),0,None)
    def shoot(P0,full=False):
        C=(P0**2+a*a*np.sin(tb)**2)/(1+a*a*np.cos(tb)**2)
        sR=[np.sqrt((x*x+a*a)**2-C*d) for x,d in zip(r,Dr)]
        F=lambda i,t,P:(P/sR[i],-a*a*np.sin(t)*np.cos(t)*(C+1)/sR[i])
        t,P=tb.copy(),P0.copy(); T=[t]
        for j in range(N):
            i=2*j; k1=F(i,t,P); k2=F(i+1,t+h/2*k1[0],P+h/2*k1[1]); k3=F(i+1,t+h/2*k2[0],P+h/2*k2[1]); k4=F(i+2,t+h*k3[0],P+h*k3[1])
            t=t+h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); P=P+h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); T.append(t)
        return (np.array(T),np.array(sR[::2])) if full else t-tb
    P=np.zeros(n-2); e=1e-5
    for _ in range(8): f0=shoot(P); P=P-f0*e/(shoot(P+e)-f0)
    T,sR=shoot(P,True); R=r[::2,None]; Sg=R*R+a*a*np.cos(T)**2
    J=np.gradient(T,tb,axis=1); A=J*np.sin(T)*sR/X; lam=Sg/sR; w=np.full(N+1,h); w[[0,-1]]=h/2
    ell=(w[:,None]*lam).sum(0); I=3/(4*np.pi)*2*np.pi*(tb[1]-tb[0])*((w[:,None]*A*lam).sum(0)/ell).sum()
    Ab,Ac=[4*np.pi*(x*x+a*a)/X for x in (rb,rc)]; S=3/(12*np.pi)*(Ab+Ac+np.sqrt(Ab*Ac))
    x2=(1-a*a-a*a/(rb*rc)); ok=S<=I+2e-5 and I<=1+2e-5 and J.min()>0 and abs(rb*rb+rb*rc+rc*rc-x2)<1e-12 and (a==0 or S<1); good&=ok
    print(f"m={m} a={a} rb={rb:.4f} rc={rc:.4f} miss={abs(shoot(P)).max():.1e} min theta'={J.min():.3f} max|P0|={abs(P).max():.3f}  S={S:.6f}  I={I:.6f}  {'ok' if ok else 'FAILED'}"); return S,I
res=[run(m,a) for m,a in ((.1,0),(.1,.05),(.1,.09),(.15,.1),(.15,.14),(.18,.1),(.2,.15),(.2,.19))]
c1=not max(S for S,I in res)<=.999; c2=not all(I<=.99 for S,I in res); good&=c1 and c2
print("control: the bound S <= 0.999 is rejected:","ok" if c1 else "FAILED"); print("control: the bound I <= 0.99 is rejected:","ok" if c2 else "FAILED")
print("RESULT ALL CHECKS PASSED" if good else "RESULT FAILED")
