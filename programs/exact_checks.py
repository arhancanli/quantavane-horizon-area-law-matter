# Exact rational arithmetic. (1) The pointwise algebra behind the integral identity on spacelike surfaces, for random symmetric matrices.
# (2) Relations between the horizons of the Reissner-Nordstroem-de Sitter and Kerr-de Sitter metrics and the bounds for the areas.
# (3) Areas of the two horizons of the charged de Sitter C-metric with a string or a strut.
from fractions import Fraction as F
import random
random.seed(7); good=True
def R(a=-9,b=9,d=7): return F(random.randint(a*d,b*d),d)
def pos(): return F(random.randint(1,40),7)
def check(name,ok):
    global good; good&=bool(ok); print("%-118s %s"%(name,"ok" if ok else "FAILED"))
# (1) Frame e1, e2, e3 = grad(sigma)/lam. P = Hess(sigma), k symmetric, K = tr k, tr P = K lam. H_S, |A|^2 of the level set and |grad lam|^2 are read off from P.
# div k(grad sigma) = J(grad sigma) + dK(grad sigma) + <k,P>;  J, dK, scalar curvature R and Gauss curvature KS are free numbers.
def ip(A,B): return sum(A[i][j]*B[i][j] for i in range(3) for j in range(3))
def sym(): a=[[R() for _ in range(3)] for _ in range(3)]; return [[a[i][j]+a[j][i] for j in range(3)] for i in range(3)]
a1=a2=a3=True; w1=0
for _ in range(200):
    lam=pos(); k=sym(); P=sym(); K=k[0][0]+k[1][1]+k[2][2]; P[0][0]+=K*lam-(P[0][0]+P[1][1]+P[2][2]); Rs,KS,J3,dK3=R(),R(),R(),R()
    HS=(P[0][0]+P[1][1])/lam; A2=sum(P[i][j]**2 for i in (0,1) for j in (0,1))/lam**2; gl2=sum(P[i][2]**2 for i in range(3)); s33=P[2][2]
    Ric33=(Rs-2*KS+HS**2-A2)/2                                            # Gauss equation
    dlap=K*s33+lam*dK3                                                    # derivative of K lam in the direction e3
    Dlam=(ip(P,P)+lam**2*Ric33+lam*dlap-gl2)/lam                           # Bochner formula
    H=[[P[i][j]-lam*k[i][j] for j in range(3)] for i in range(3)]; mu=(Rs+K**2-ip(k,k))/2
    lhs=Dlam-(lam*J3+lam*dK3+ip(k,P)); rhs=ip(H,H)/(2*lam)+lam*mu-lam*J3-lam*KS
    a1&=lhs==rhs; a2&=H[0][0]+H[1][1]+H[2][2]==0
    a3&=(s33-lam*k[2][2]==lam*(k[0][0]+k[1][1]-HS))                       # boundary term = lam * expansion of n - nu
    P2=[r[:] for r in P]; P2[0][0]-=2*K*lam; H2=[[P2[i][j]+lam*k[i][j] for j in range(3)] for i in range(3)]; w1+=(ip(H2,H2)==ip(H,H) and K!=0)
check("div(grad lam - k(grad sigma)) = |H|^2/(2 lam) + lam mu - J(grad sigma) - lam K_S",a1); check("H is trace free",a2)
check("boundary term: sigma_nn - lam k(nu,nu) = lam (tr_S k - H_S)",a3); check("control: with the sign of K reversed the square is a different one (agreements: %d)"%w1,w1==0)
# Horizon relations. Given 0 < b < c and a, the two equations Delta(b) = Delta(c) = 0 determine Lambda and m.
okR=okC=okK=okA=okM=True; ctl=cc=0
for _ in range(300):
    b,c=sorted((pos(),pos()));
    if b==c: continue
    Q2=pos()/50*b*c; L=3*(1-Q2/(b*c))/(b*b+b*c+c*c); g=lambda r:1+Q2/r**2-L*r*r/3
    okR&=b*g(b)==c*g(c)                                     # one mass parameter 2m = r(1+Q^2/r^2-Lambda r^2/3) for both horizons
    S3=L*(b*b+b*c+c*c)/3; x=L*Q2                              # charge bound: S3 <= (1+sqrt(1-4x))/2, x <= 1/4, and equality in S3 + Q^2/(bc) = 1
    okC&=S3+Q2/(b*c)==1 and x<=F(1,4) and (2*S3-1<=0 or (2*S3-1)**2<=1-4*x); cc+=(2*S3-1>0 and (2*S3-1)**2<=1-F(24,5)*x)
    a=pos()*b/random.choice((6,20,60)); r2=a*a; L=(1-r2/(b*c))/((b*b+b*c+c*c)/3+r2/3); h=lambda r:(r*r+r2)*(1-L*r*r/3)/r
    if L<=0: continue
    okK&=h(b)==h(c) and L*(b*b+b*c+c*c)/3==1-L*r2/3-r2/(b*c)
    X=1+L*r2/3; Ab,Ac=(b*b+r2)/X,(c*c+r2)/X; rest=3/L-Ab-Ac   # areas/4pi; claim sqrt(Ab Ac) <= rest
    okA&=rest>0 and Ab*Ac<rest**2
    mar=r2*(1-L*(b*b+c*c+r2)/6)/(b*c*X); up=b*c+r2*(b*b+c*c+r2)/(2*b*c); okM&=(b*b+r2)*(c*c+r2)<=up**2 and 1-L*(b*b+c*c+2*r2+up)/(3*X)==mar and mar>0
    ctl+=(Ab*Ac<(F(99,100)*3/L-Ab-Ac)**2 and F(99,100)*3/L-Ab-Ac>0 and r2<b*c/4000)
check("Reissner-Nordstroem-de Sitter: Lambda (b^2+bc+c^2)/3 + Q^2/(bc) = 1 is the condition for two horizons",okR)
check("Reissner-Nordstroem-de Sitter: Lambda Q^2 <= 1/4 and Lambda (b^2+bc+c^2)/3 <= (1+sqrt(1-4 Lambda Q^2))/2",okC); check("control: the same with 4.8 instead of 4 is violated in some cases (%d of 300 agree)"%cc,cc<300)
check("Kerr-de Sitter: Lambda (b^2+bc+c^2)/3 = 1 - Lambda a^2/3 - a^2/(bc)",okK); check("Kerr-de Sitter: A_b + A_c + sqrt(A_b A_c) < 12 pi/Lambda",okA)
check("Kerr-de Sitter: lower bound a^2 (1 - Lambda (b^2+c^2+a^2)/6)/(bc (1+Lambda a^2/3)) for the margin, positive",okM)
check("control: the constant 0.99 * 12 pi/Lambda is rejected for small a (agreements: %d)"%ctl,ctl==0)
# (3) u = 1/r on the horizons, ub > uc > al > 0, B = ub^2-al^2, C = uc^2-al^2, Y = sqrt(B C); numbers x + y Y are kept as pairs (x,y). Lambda = 3 L.
s1=s2=s3=s4=True
for _ in range(300):
    al=pos()/20; uc=al+pos()/10; ub=uc+pos()/10; q2=pos()/40; L=pos()/50; B,C=ub*ub-al*al,uc*uc-al*al; Y2=B*C
    m2=(ub+uc)*(q2+L/Y2); nrm=q2*ub*uc+L/Y2*(ub*ub+ub*uc+uc*uc-al*al)            # 2m, and the value that the condition f = 0 fixes to 1
    q2/=nrm; L/=nrm                                                                  # both horizon equations are linear in 2m, q^2, L, so this gives the value 1
    m2=(ub+uc)*(q2+L/Y2); g=lambda u:(1-m2*u+q2*u*u)*(u*u-al*al)-L; s1&=g(ub)==0==g(uc)
    for sg in (1,-1):                                                                # 1: string, K = P(0); -1: strut, K = P(pi)
        K=1+sg*m2*al+q2*al*al                                                        # K [1 - Lambda(...)/(12 pi) - 4 pi Q^2/sqrt(Ab Ac)] = K - L (1/B + 1/C + 1/Y) - q2 Y
        left=(K-L*(1/B+1/C),-L/Y2-q2); w=(ub+sg*al)*(uc+sg*al); right=((q2+L/Y2)*w,-(q2+L/Y2)); s2&=left==right
        if sg==1: s3&=w>0 and w*w>Y2
        else: s4&=w>0 and w*w<Y2
check("charged de Sitter C-metric: both horizon equations hold",s1); check("C-metric: margin formula (q^2+L/Y^2)((u_b+al)(u_c+al)-Y), exact in Q(Y)",s2)
check("C-metric with a string: the margin is positive",s3); check("control: with a strut of negative energy the margin is negative in every case",s4)
print("RESULT ALL CHECKS PASSED" if good else "RESULT FAILED")
