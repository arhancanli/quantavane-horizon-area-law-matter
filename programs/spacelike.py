# Floating point, two-dimensional finite differences. Schwarzschild-de Sitter metric, Lambda = 3, m = .1.
# Axisymmetric spacelike surfaces u = F(r,theta) in ds^2 = -f du^2 - 2 du dr + r^2 dOmega^2, from r_b to r_c. On them the equation
# Lap s = K|grad s|, s = 0 at r_b, s = 1 at r_c, is solved.  I = (3/4pi) int |grad s| dv,  R = (1/4pi) int |Hess s - k|grad s||^2/(2|grad s|) dv.
# Part A: I + R = 1 (vacuum), second order convergence; control: the equation with the other sign.
# Part B: surfaces that approach a null surface with a crease on the equator: s tends to the affine parameter on the rays near the pole, and I stays below 1
# and above the value I_reach of the rays that run from r_b to r_c. The number 4 pi is not put into the solution.
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as sl
m=.1; f=lambda r:1-2*m/r-r*r; fp=lambda r:2*m/r**2-2*r
rt=np.sort(np.roots([-1,0,1,-2*m]).real); rb,rc=rt[1],rt[2]; D=rc-rb
def geom(r,th,F,dr,dt):
    Fr=np.gradient(F,dr,axis=0,edge_order=2)
    E=np.concatenate([F[:,:1],F,F[:,-1:]],1); Ft=(E[:,2:]-E[:,:-2])/(2*dt)
    Frr=np.gradient(Fr,dr,axis=0,edge_order=2); Ftt=(E[:,2:]-2*F+E[:,:-2])/dt**2
    E=np.concatenate([Fr[:,:1],Fr,Fr[:,-1:]],1); Frt=(E[:,2:]-E[:,:-2])/(2*dt)
    ff,fd=f(r),fp(r); S,C=np.sin(th),np.cos(th)
    q=-(2*Fr+ff*Fr**2+Ft**2/r**2); assert q.min()>0,('not spacelike',q.min())
    al=q**-.5
    hrr=-ff*Fr**2-2*Fr; hrt=-ff*Fr*Ft-Ft; htt=r**2-ff*Ft**2; dh=hrr*htt-hrt**2
    uu=fd/2+ff*fd/2*Fr; ur=fd/2*Fr; rr=-Frr; rT=-Frt+Ft/r; tt=-Ftt-r-ff*r*Fr
    krr=-al*(Fr**2*uu+2*Fr*ur+rr); krt=-al*(Fr*Ft*uu+Ft*ur+rT); ktt=-al*(Ft**2*uu+tt)
    kpp=al*(r+ff*r*Fr+C/S*Ft)/r**2           # k(e_phi,e_phi), unit vector
    i=(htt/dh,-hrt/dh,hrr/dh)
    K=i[0]*krr+2*i[1]*krt+i[2]*ktt+kpp
    return dict(hrr=hrr,hrt=hrt,htt=htt,i=i,dh=dh,sq=np.sqrt(dh)*r*S,K=K,k=(krr,krt,ktt,kpp))
def solve(F,nr,nt,sgn=1.,it=60,tol=1e-9):
    r1=np.linspace(rb,rc,nr+1); dr=r1[1]-r1[0]; t1=(np.arange(nt)+.5)*np.pi/nt; dt=np.pi/nt
    r,th=np.meshgrid(r1,t1,indexing='ij'); g=geom(r,th,F(r,th) if callable(F) else F,dr,dt)
    N=(nr+1)*nt; ix=np.arange(N).reshape(nr+1,nt)
    # derivative matrices, even across the axis
    e=lambda i,j,v:(i.ravel(),j.ravel(),(v*np.ones(i.shape)).ravel())
    def mat(L): return sp.csr_matrix((np.concatenate([a[2] for a in L]),(np.concatenate([a[0] for a in L]),np.concatenate([a[1] for a in L]))),shape=(N,N))
    jp=np.minimum(np.arange(nt)+1,nt-1); jm=np.maximum(np.arange(nt)-1,0)
    Dt=mat([e(ix,ix[:,jp],1/(2*dt)),e(ix,ix[:,jm],-1/(2*dt))])
    I=ix[1:-1]; Dr=mat([e(I,ix[2:],1/(2*dr)),e(I,ix[:-2],-1/(2*dr)),e(ix[:1],ix[:1],-1.5/dr),e(ix[:1],ix[1:2],2/dr),e(ix[:1],ix[2:3],-.5/dr),e(ix[-1:],ix[-1:],1.5/dr),e(ix[-1:],ix[-2:-1],-2/dr),e(ix[-1:],ix[-3:-2],.5/dr)])
    sq=g['sq']; A,B,Cc=[sq*x for x in g['i']]
    Ap=(A[1:]+A[:-1])/2; L=[e(I,ix[2:],Ap[1:]/dr**2),e(I,ix[:-2],Ap[:-1]/dr**2),e(I,I,-(Ap[1:]+Ap[:-1])/dr**2)]
    # theta flux: half points, metric factor vanishes on the axis
    Cp=np.zeros((nr+1,nt+1)); Cp[:,1:-1]=(Cc[:,1:]+Cc[:,:-1])/2
    L+=[e(ix[1:-1,:-1],ix[1:-1,1:],Cp[1:-1,1:-1]/dt**2),e(ix[1:-1,1:],ix[1:-1,:-1],Cp[1:-1,1:-1]/dt**2),e(I,I,-(Cp[1:-1,1:]+Cp[1:-1,:-1])/dt**2)]
    Lap=mat(L); dg=lambda x:sp.diags(x.ravel())
    inner=np.zeros((nr+1,nt)); inner[1:-1]=1
    # mixed terms d_r(B d_t) + d_t(B d_r): B is even across the axis (sin times odd)
    Lap=Lap+dg(inner)@(Dr@dg(B)@Dt+Dt@dg(B)@Dr)
    s=((r-rb)/D).ravel(); bd=1-inner.ravel(); rhs=np.zeros(N); rhs[ix[-1]]=1
    i=g['i']
    for n in range(it):
        a,b=Dr@s,Dt@s; ur=i[0].ravel()*a+i[1].ravel()*b; ut=i[1].ravel()*a+i[2].ravel()*b
        lam=np.sqrt(np.maximum(ur*a+ut*b,1e-30)); c=sgn*(sq*g['K']).ravel()*inner.ravel()/lam
        M=Lap-sp.diags(c*ur)@Dr-sp.diags(c*ut)@Dt+sp.diags(bd)
        new=sl.spsolve(M.tocsc(),rhs); d=abs(new-s).max(); s=new
        if d<tol: break
    a,b=Dr@s,Dt@s; ur=i[0].ravel()*a+i[1].ravel()*b; ut=i[1].ravel()*a+i[2].ravel()*b; lam=np.sqrt(ur*a+ut*b).reshape(r.shape)
    sh=lambda x:x.reshape(r.shape); a,b,ur,ut=map(sh,(a,b,ur,ut)); G=lambda x:sh(Dr@x.ravel()); T=lambda x:sh(Dt@x.ravel())
    odd=lambda x:(np.concatenate([x[:,1:],-x[:,-1:]],1)-np.concatenate([-x[:,:1],x[:,:-1]],1))/(2*dt)
    # Hessian: Christoffel symbols of h, first kind
    hrr,hrt,htt=g['hrr'],g['hrt'],g['htt']
    c_rrr=G(hrr)/2; c_t_rr=G(hrt)-T(hrr)/2; c_r_rt=T(hrr)/2; c_t_rt=G(htt)/2; c_r_tt=odd(hrt)-G(htt)/2; c_t_tt=T(htt)/2
    Hrr=G(a)-ur*c_rrr-ut*c_t_rr; Hrt=G(b)-ur*c_r_rt-ut*c_t_rt; Htt=odd(b)-ur*c_r_tt-ut*c_t_tt; Hpp=ur/r+ut*np.cos(th)/np.sin(th)
    k=g['k']; P=Hrr-sgn*lam*k[0]; Q=Hrt-sgn*lam*k[1]; W=Htt-sgn*lam*k[2]; Z=Hpp-sgn*lam*k[3]
    x,y,z=i; m11=x*P+y*Q; m12=x*Q+y*W; m21=y*P+z*Q; m22=y*Q+z*W; H2=m11**2+2*m12*m21+m22**2+Z**2
    wr=np.ones(nr+1); wr[0]=wr[-1]=.5; w=wr[:,None]*dr*dt*2*np.pi*sq
    return dict(I=3/(4*np.pi)*(w*lam).sum(),R=1/(4*np.pi)*(w*H2/(2*lam)).sum(),n=n+1,d=d,s=s.reshape(r.shape),r1=r1,t1=t1,tr=abs((m11+m22+Z)/lam).max())
def table(nr,nL=260,sub=24):       # D(r,L), Delta(r,L): rays from (r) to r_c
    rr=np.linspace(rb,rc,nr*sub+1); h=f(rr)/rr**2; hm=(1/(27*m*m)-1); L=np.sin(np.linspace(0,1,nL)*np.pi/2)*.985/np.sqrt(hm)
    ff=f(rr); q=np.sqrt(1-L[:,None]**2*h)
    up=L[:,None]**2/rr**2/(q*(1+q)); dp=L[:,None]/(rr**2*q); d=rr[1]-rr[0]
    cum=lambda x:np.concatenate([np.cumsum(((x[:,1:]+x[:,:-1])/2*d)[:,::-1],1)[:,::-1],np.zeros((nL,1))],1)[:,::sub]
    return L,cum(up),cum(dp),cum(1/q)
good=True
def check(name,ok): global good; good&=bool(ok); print('  %-100s %s'%(name,'ok' if ok else 'FAILED'),flush=True)
print('r_b, r_c = %.6f, %.6f'%(rb,rc)); check('r_b^2 + r_b r_c + r_c^2 = 1',abs(rb*rb+rb*rc+rc*rc-1)<1e-12)
F0=lambda r,t:-.7*(r-rb)
F1=lambda r,t:-.7*(r-rb)+.12*np.cos(t)+.10*(r-.5)*np.cos(t)**2+.05*np.sin(3*r)*np.cos(t)**3
for nm,F,sg in (('spherical',F0,1),('not spherical',F1,1),('other sign',F1,-1)):
    v=[]
    for n in ((32,24),(64,48)):
        o=solve(F,*n,sgn=sg); v.append(o['I']+o['R']-1); print('A %-14s grid %d x %d: I=%.5f R=%.5f I+R=%.5f'%(nm,*n,o['I'],o['R'],1+v[-1]),flush=True)
    if sg==1: check('I + R = 1 within 1e-3 on the finer grid, error divided by 3 to 5',abs(v[1])<1e-3 and 3<v[0]/v[1]<5)
    else: check('control: with the other sign I + R is not 1',min(abs(x) for x in v)>1)
Aw=.3; nr,nt,om=100,120,.06; L,U,Dl,Af=table(nr); t1=(np.arange(nt)+.5)*np.pi/nt; w=lambda x:Aw*np.cos(x)**2
u=np.full((nr+1,nt),-1e9)
for sg in (1,-1): u=np.maximum(u,(w(t1[None,None,:]+sg*Dl[:,:,None])-U[:,:,None]).max(0))
ker=np.exp(-.5*(np.arange(-nt,nt+1)*np.pi/nt/om)**2); ker/=ker.sum()
ext=np.concatenate([u[:,::-1],u,u[:,::-1]],1); us=np.array([np.convolve(e,ker,'same') for e in ext])[:,nt:2*nt]
r1=np.linspace(rb,rc,nr+1); tc=np.linspace(1e-4,np.pi/2-1e-4,801); dw=np.abs(np.gradient(w(tc),tc)); ir=range(nr+1)
Dlt,Ut,At=[np.array([np.interp(dw,L,Z[:,j]) for j in ir]) for Z in (Dl,U,Af)]
th=tc+Dlt; uu=w(tc)-Ut; ok=(th[0]<np.pi/2)&(np.gradient(th[0],tc)>0); S=1-At/At[0]; ss=np.linspace(0,1,81)
RR=np.array([np.interp(ss,S[:,q],r1) for q in range(len(tc))]).T; X,Y=[np.array([np.interp(RR[:,q],r1,Z[:,q]) for q in range(len(tc))]).T for Z in (th,uu)]
gr=lambda x:np.gradient(x,tc,axis=1); g2=-f(RR)*gr(Y)**2-2*gr(Y)*gr(RR)+RR**2*gr(X)**2
Ar=4*np.pi*(np.sqrt(np.maximum(g2,0))*RR*np.sin(X)*ok)@np.gradient(tc); Ir=3/(4*np.pi)*((Ar[1:]+Ar[:-1])/2*np.diff(ss)).sum()
print('B rays from r_b to r_c: from the caps theta_c < %.3f and its mirror image; part of A_b covered %.4f, I_reach = %.4f'%(tc[ok].max(),Ar[0]/(4*np.pi*rb**2),Ir))
check('the rays that reach r_b cover it, within 2e-3',abs(Ar[0]/(4*np.pi*rb**2)-1)<2e-3)
dev=[]
for eta in (.3,.15,.08):
    o=solve((1-eta)*us+eta*(-(r1-rb))[:,None],nr,nt); e=abs(o['s'][:,0]-(r1-rb)/D).max(); dev.append(e)
    print('B eta %.2f: I=%.5f R=%.5f I+R=%.5f  max |s - affine parameter| on the axis %.4f'%(eta,o['I'],o['R'],o['I']+o['R'],e),flush=True); check('I_reach < I < 1',Ir<o['I']<1)
check('deviation from the affine parameter decreases with eta',dev[1]<.7*dev[0] and dev[2]<.7*dev[1])
print('RESULT ALL CHECKS PASSED' if good else 'RESULT FAILED')
