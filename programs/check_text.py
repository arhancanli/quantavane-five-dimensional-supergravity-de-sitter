"""Test of the formulas and constants of the paper (floating point and 200-bit ball arithmetic at sample points; this is a test, not a part of the proof).
usage: python check_text.py [SECONDS]
1 the potential as printed in the paper against the table of check5.py     2 the identities behind the inequalities for P, N and the mixed terms; the facts about the chamber;
  the conditions (E1) to (E5) for small three-form part with the multipliers of the paper
3 the blocks of the remainder in the theorem near the ray, and the equations of the rows 2, 2'     4 its constants     5 its main inequality as a form in all 21 entries of Y, with a control"""
import sys, time, itertools
import numpy as np
from flint import arb, ctx
import check5
T0=time.time(); LIM=float(sys.argv[1]) if len(sys.argv)>1 else 100.; rng=np.random.default_rng(7); ok=True
PR={0:(1,2),1:(0,2),2:(0,1)}
def say(name,good,extra=''):
    global ok; ok&=bool(good); print(('ok     ' if good else 'FAILED ')+name,extra,flush=True)
def V(c,s,Y):
    """the potential, typed from the paper; c, s: cosh X_r, sinh X_r (r = 1..4 -> 0..3); Y: 6x6, axes 2,3,4,2',3',4'"""
    c1,s1=c[0],s[0]; A=lambda i,j:Y[i][j]; B=lambda i,j:Y[i][j+3]; D=lambda i,j:Y[i+3][j+3]; P=c[1]*c[2]*c[3]; pi=s[1]*s[2]*s[3]; Sp=s[1]*s[1]+s[2]*s[2]+s[3]*s[3]; F=0; L=0; R=0; W=0
    for i in range(3):
        F=F+P*(A(i,i)*A(i,i)+D(i,i)*D(i,i)); L=L-2*pi*A(i,i)*D(i,i); R=R+B(i,i)*B(i,i); W=W+(4+Sp)*B(i,i)*B(i,i)-2*A(i,i)*D(i,i)
    for u,(i,j) in PR.items():
        cu,su,ci,cj,si,sj=c[u+1],s[u+1],c[i+1],c[j+1],s[i+1],s[j+1]; g=si*si+sj*sj; a,b,d,e=A(i,j),D(i,j),B(i,j),B(j,i)
        F=F+cu*((4+g)*(a*a+b*b)-2*(A(i,i)*A(j,j)+D(i,i)*D(j,j))); L=L-2*su*g*a*b-4*su*(B(i,i)*B(j,j)-d*e); R=R+ci*cj*(d*d+e*e)-2*si*sj*d*e
        W=W+ci*cj*(4+su*su)*(d*d+e*e)-2*si*sj*su*su*d*e-2*ci*cj*(A(i,i)*D(j,j)+A(j,j)*D(i,i))-4*si*sj*(B(i,i)*B(j,j)-a*b)
    return c1*F+s1*L+s1*s1*R+W
def Vr(c,s,Y,r):
    """derivative with respect to X_r: V is quadratic in (c_r, s_r), so the difference with step 1 is exact"""
    def f(h): a,b=list(c),list(s); a[r]=c[r]+h*s[r]; b[r]=s[r]+h*c[r]; return V(a,b,Y)
    return (f(1)-f(-1))/2
def chamber(m):
    while True:
        X=np.array([rng.uniform(.02,m),*(rng.random(2)*m),rng.uniform(-m,m)*rng.choice([1,.2])]); X[1:3]=sorted(X[1:3])[::-1]
        if X[2]>=abs(X[3]) and X[0]>=X[1] and X[0]>=X[1]+X[2]+X[3]: return X
sym=lambda M:M+M.T
def bil(f,A,B): return (f(A+B)-f(A-B))/4
def main():
    # 1
    w=0.
    for _ in range(12):
        X=chamber(3.); Y=sym(rng.normal(size=(6,6))); w=max(w,abs(V(np.cosh(X),np.sinh(X),Y)/float(check5.value(Y.tolist(),[arb(float(x)) for x in X]).mid())-1))
    say('potential of the paper = table of check5.py',w<1e-10,'%.1e'%w)
    # 2 identities
    W={k:0. for k in 'PMN'}
    for it in range(150):
        X=chamber(2.5); c,s=np.cosh(X),np.sinh(X); c1,s1=c[0],s[0]; y=s1*s1; C,D=c[1:],s[1:]; P=C.prod(); pi=D.prod(); Sp=D@D; g=[D[i]**2+D[j]**2 for i,j in PR.values()]; rho=D/s1
        Q=lambda Y:V(c,s,Y); De=lambda Y:Vr(c,s,Y,0)*c1/s1; Y=sym(rng.normal(size=(6,6))); A,Ap,B=Y[:3,:3],Y[3:,3:],Y[:3,3:]; z=np.diag(B)
        # P: D - Q = 2 f(A,A') + rest, with the split beta; f on B gives the form in z, d, e
        be=rng.normal(size=3); phi=y-Sp-2*pi/s1; size=abs(De(Y))+abs(Q(Y)); aa=2*(1-pi/s1)*np.diag(A)@np.diag(Ap); bb=2*(1-pi/s1)*z@z; form=phi*z@z
        for u,(i,j) in PR.items():
            r=D[i]*D[j]+rho[u]*g[u]/2; aa+=2*C[i]*C[j]*(A[i,i]*Ap[j,j]+A[j,j]*Ap[i,i])-4*r*A[i,j]*Ap[i,j]; bb+=2*C[i]*C[j]*(B[i,j]**2+B[j,i]**2)-4*be[u]*B[i,j]*B[j,i]-4*(r-be[u])*z[i]*z[j]
            form+=4*(be[u]-rho[u]*(1+g[u]/2))*z[i]*z[j]+C[i]*C[j]*(y-D[u]**2)*(B[i,j]**2+B[j,i]**2)-2*(D[i]*D[j]*(y-D[u]**2+2)+2*be[u]-2*rho[u])*B[i,j]*B[j,i]
        W['P']=max(W['P'],abs(De(Y)-Q(Y)-aa+bb-form)/size)
        # N
        bh=1+rng.random(); psi=(c1**2+bh*y)/s1; nu=rng.normal(size=3); KK=(1+bh)*c1*P; Hh=KK-bh-psi*pi; pos=0.; aa=2*Hh*np.diag(A)@np.diag(Ap); bb=2*Hh*z@z; form=(2*c1*(c1-P)+bh*(c1**2+1+Sp-2*c1*P)-2*psi*pi)*z@z
        for u,(i,j) in PR.items():
            for G in (A,Ap): pos+=(1+bh)*c1*(C[u]*(C[i]-C[j])**2*G[i,j]**2+2*(P-C[u])*(G[i,i]*G[j,j]-G[i,j]**2))
            h=KK-bh*C[i]*C[j]; xi=D[u]*g[u]*psi/2-bh*D[i]*D[j]-nu[u]; aa+=2*h*(A[i,i]*Ap[j,j]+A[j,j]*Ap[i,i])-4*(nu[u]+xi)*A[i,j]*Ap[i,j]; bb+=2*h*(B[i,j]**2+B[j,i]**2)-4*nu[u]*B[i,j]*B[j,i]-4*xi*z[i]*z[j]
            form+=4*(nu[u]-D[u]*psi*(1+g[u]/2))*z[i]*z[j]+C[i]*C[j]*(c1-C[u])*(2*c1+bh*(c1-C[u]))*(B[i,j]**2+B[j,i]**2)-2*(D[i]*D[j]*(2*c1**2+bh*(y+D[u]**2))-2*D[u]*psi+2*nu[u])*B[i,j]*B[j,i]
        W['N']=max(W['N'],abs(De(Y)+bh*Q(Y)-KK*(2*np.sum(Y*Y)-np.trace(Y)**2)-pos-aa+bb-form)/(size+KK*np.sum(Y*Y)))
        # M
        a,b,m,n=rng.normal(size=(4,3)); n+=b*(-(a@m+b@n)/(b@b)); k=rng.random(); et=rng.random()*k; chi=c1/s1+k*s1; f,h,v,w_=a*m,b*n,a*n,b*m; p_,n_=np.r_[a,b],np.r_[m,n]
        t=-P*(1+k*c1)*(f@f+h@h)-(2*c1+k*(2+y+Sp))*f@h+chi*pi*(v@v+w_@w_)+k*(v-w_)@(v-w_)
        for u,(i,j) in PR.items():
            i1,i2,j1,j2,l1,l2,r1,r2=a[i]*m[j],a[j]*m[i],b[i]*n[j],b[j]*n[i],a[i]*n[j],a[j]*n[i],b[i]*m[j],b[j]*m[i]; su=D[u]
            t+=C[u]*(1+k*c1)*((i1-i2)**2+(j1-j2)**2)+2*chi*su*(i1-i2)*(j1-j2)-C[u]*(2+g[u])*(1+k*c1)*(f[i]*f[j]+h[i]*h[j])-C[i]*C[j]*(2*c1+k*(2+y+su**2))*(f[i]*h[j]+f[j]*h[i])+su*g[u]*chi*(v[i]*v[j]+w_[i]*w_[j])+D[i]*D[j]*(2*c1+k*(y+su**2))*(v[i]*w_[j]+v[j]*w_[i])+k*(C[i]*C[j]*((l1-r2)**2+(l2-r1)**2)-2*D[i]*D[j]*(l1-r2)*(l2-r1))
        p2,n2=np.outer(p_,p_),np.outer(n_,n_); W['M']=max(W['M'],abs(t+bil(De,p2,n2)/c1+k*bil(Q,p2,n2))/((p_@p_)*(n_@n_)*c1**2*P**2))
    for k in 'PMN': say('identity behind (%s), 150 points'%k,W[k]<1e-9,'%.1e'%W[k])
    facts(); small(); ray()
def facts():
    """lemma on the chamber, parts (b) to (e): product formulas and signs"""
    w=0.; lo=9.
    for _ in range(4000):
        X=chamber(rng.choice([.5,2.,4.])); c,s=np.cosh(X),np.sinh(X); c1,s1=c[0],s[0]; P=c[1]*c[2]*c[3]; pi=s[1]*s[2]*s[3]; Sp=s[1]**2+s[2]**2+s[3]**2; x1,x2,x3,x4=X; y=s1*s1; b=1+rng.random(); psi=(c1*c1+b*y)/s1; sh=np.sinh; ch=np.cosh
        E=4*sh((x1+x2+x3-x4)/2)*sh((x1+x2-x3+x4)/2)*sh((x1-x2+x3+x4)/2)*sh((x1-x2-x3-x4)/2); w=max(w,abs(2+y+Sp-2*c1*P-2*s1*pi-E)/(c1*c1*P)); m=x2+x3+x4; w=max(w,abs(sh(m)**3-sh(m)*Sp-2*pi-2*ch(m)*sh(x2+x3)*sh(x2+x4)*sh(x3+x4))/ch(m)**3)
        lo=min(lo,(s1**3-s1*Sp-2*pi)/c1**3,(2*c1*(c1-P)+b*(c1*c1+1+Sp-2*c1*P)-2*psi*pi)/(c1*P*b*c1))
        for l,(i,j) in PR.items():
            cl,sl,ci,cj,si,sj=c[l+1],s[l+1],c[i+1],c[j+1],s[i+1],s[j+1]; g=si*si+sj*sj; A,a,p,q=x1+X[l+1],x1-X[l+1],X[i+1]+X[j+1],X[i+1]-X[j+1]
            for sg,(A_,a_,p_,q_) in ((1,(A,a,p,q)),(-1,(a,A,q,p))):
                d=ci*cj*(c1-cl)**2-sg*(si*sj*(y+sl*sl)+s1*sl*g); f=2*sh(A_/2)**2*ch(q_/2)**2*(ch(a_)-ch(p_))+4*sh(a_/2)**2*sh(q_/2)**2*(ch(A_/2)**2+sh(p_/2)**2); w=max(w,abs(d-f)/(ci*cj*c1*c1))
            lo=min(lo,(ci*cj*(y-sl*sl)-abs(si*sj*(y-sl*sl+2)+sl*g/s1))/(ci*cj*c1*c1),((1+b)*c1*P-b*ci*cj-abs(sl*psi+b*si*sj))/(c1*P),(ci*cj*(c1-cl)*(2*c1+b*(c1-cl))-abs(si*sj*(2*c1*c1+b*(y+sl*sl))+sl*g*psi))/(ci*cj*c1*c1))
    say('lemma on the chamber: product formulas, 4000 points',w<1e-12,'%.1e'%w); say('lemma on the chamber: signs',lo>-1e-12,'%.1e'%lo)
def small():
    """conditions (E1) to (E5) with r_l = 0 and k = 2 in the two regions of the proposition on small three-form part; all numbers have to be >= 0"""
    lo={}; mat=lambda D,o:np.array([[D,o[2],o[1]],[o[2],D,o[0]],[o[1],o[0],D]]); ev=lambda M:np.linalg.eigvalsh(M)[0]
    for it in range(8000):
        plus=it%2==0
        while True:
            X=chamber(.75 if plus else .5)
            if (X[3]>=0)==plus: break
        if it%5==0: X=X*((.75 if plus else .5)/X[0])
        c,s=np.cosh(X),np.sinh(X); c1,s1=c[0],s[0]; y=s1*s1; C,D=c[1:],s[1:]; P=C.prod(); pi=D.prod(); Sp=D@D; N=y+Sp; I=np.array([PR[l] for l in range(3)]); cc=C[I[:,0]]*C[I[:,1]]; ss=D[I[:,0]]*D[I[:,1]]; g=D[I[:,0]]**2+D[I[:,1]]**2; rho=D/s1
        if plus: ka=max(0.,np.max(D*g*c1/s1/(2*(cc+ss)-D*g*s1))); eta=0.
        else: ka=eta=1.5*y
        chi=c1/s1+ka*s1; b=1+2*ka*c1; psi=(c1*c1+b*y)/s1; mu=D*g*chi; M=cc*(2*c1+ka*(2+y+D*D)); M1=C*(2+g)*(1+ka*c1); tau=ss*(2*c1+ka*(y+D*D))/2
        if plus: ze=mu; ga=M-M1-.15*mu; be=rho; nu=D*psi
        else: ze=np.full(3,3*y); ga=M+ze-M1; be=rho*(1+g/2); nu=psi*D*(1+g/2)
        de=c1-P+ka*(1+N/2-c1*P)+eta; ode=(M-M1-ga+ze)/2; H=(1+b)*c1*P-b-psi*pi; xi=D*g*psi/2-b*ss-nu; Phi=s1**3-s1*Sp-2*pi; Z=2*c1*(c1-P)+b*(c1*c1+1+Sp-2*c1*P)-2*psi*pi; Lp=np.sinh(X[0]+X[1:])/s1+ka*np.cosh(X[0]+X[1:]); Lm=np.sinh(X[0]-X[1:])/s1+ka*np.cosh(X[0]-X[1:]); om=np.array([M[i]+M[j]-M[l] for l,(i,j) in PR.items()])-c1-ka*(1+N/2)-P*(1+ka*c1)
        e=(M+ze+M1+ga)/2; w=np.array([e[i]+e[j]-e[l] for l,(i,j) in PR.items()])-de-2*P*(1+ka*c1); B=np.array([[w[1]+w[0],w[0]],[w[0],w[2]+w[0]]])
        for k,v in {'E1a':ev(mat(1-pi/s1,-be)),'E1b':min(cc-abs(ss+rho*g/2-be)),'E1c':ev(mat(Phi/s1,2*be-rho*(2+g))),'E1d':min(cc*(y-D*D)-abs(ss*(y-D*D+2)+2*be-2*rho)),'E2a':ev(mat(H,-nu)),'E2b':min((1+b)*c1*P-b*cc-abs(xi)),'E2c':ev(mat(Z,2*nu-D*psi*(2+g))),'E2d':min(cc*(c1-C)*(2*c1+b*(c1-C))-abs(ss*(2*c1*c1+b*(y+D*D))-2*D*psi+2*nu)),'E4a':eta+chi*pi,'E4b':min(ze-abs(mu)),'E4c':min(4*ka*cc-ze-abs(mu-4*ka*ss)),'E4d':min(np.min(ga+2*tau),np.min(ga-2*tau)),'E4e':min(np.min(4*Lp-ga-2*tau),np.min(4*Lm-ga+2*tau)),'E5a':ev(mat(de,ode)),'E5b':ev(B),'E6':1-2*ka*c1}.items(): k+=' +' if plus else ' -'; lo[k]=min(lo.get(k,9.),v)
    bad=[k for k,v in lo.items() if v<-1e-12]; say('conditions (E1) to (E6) for small three-form part, 8000 points',not bad,str(bad)); print('   '+', '.join('%s %.1e'%(k,v) for k,v in lo.items()))
def point():
    """point of the region 3/2 <= X1 <= 4, X1-X2 <= 1/5, X3+|X4| <= 1/5 in the chamber; corners and edges often"""
    l=lambda m,lo=-6:m*(1. if rng.random()<.25 else rng.random() if rng.random()<.5 else 10**rng.uniform(lo,0)); X1=rng.choice([1.5,4.,rng.uniform(1.5,4),rng.uniform(1.5,2)]); d=l(.2)
    if rng.random()<.5: t=min(d,.2)*(1. if rng.random()<.3 else rng.random()); r=l(t); return X1,X1-d,(t+r)/2,(t-r)/2,d,t,r
    r=l(.2); t=min(l(r),d); return X1,X1-d,(t+r)/2,(t-r)/2,d,t,r
def numbers(X1,X2,X3,X4,d,t,r):
    c=np.cosh([X1,X2,X3,X4]); s=np.sinh([X1,X2,X3,X4]); s[2]=np.sinh(X3); ch=lambda x:2*np.sinh(x/2)**2; e=ch(d); C=c[0]*c[1]; p=C-1-e; J=e*(2*C-e); q=s[2]*s[3]; K=c[2]*c[3]; S=2*np.sinh(t/2)*np.cosh(r/2); R=2*np.sinh(r/2)*np.cosh(t/2); g=s[2]**2+s[3]**2
    return dict(c=c,s=s,e=e,C=C,p=p,J=J,H=J+2*p,q=q,K=K,S=S,R=R,g=g,A0=2+J/p,ct=ch(t),cr=ch(r),D=(S*R/(c[2]+c[3]))**2/K,om=4*max(q,0)/p,d=d)
def blocks(n):
    C,p,J,H,q,K,S,R,g,A0,om,e,D,ct,cr=[n[k] for k in 'C p J H q K S R g A0 om e D ct cr'.split()]; Om=2-om; K1=-q*(2+D)/p
    return dict(a=om*C*K+C*K1,B=4+2*g-2*q*A0-2*om*(1+p*q),G=4+2*g+4*q/p-om*(4+H+g),
      N0=Om*(C*cr+q*(1+e))+om*(1+K)-q*A0+(C-1)*K1+g,N1=Om*(C*ct-q*(1+e))-om*(1+K)+q*A0+(C+1)*K1-g,Z=2*J*(1-1/p)-om*(4+J+R*R)+2*R*R/p,X=2*H+4+4*p+2*A0-om*(4+H+g+2*p+2*q)-2*S*S/p,
      De=2*J*(1-1/p)+2*ct*(H+2)-om*(4*K+J+ct*H)+K1*(4+H)-g*H/p,Et=2*(K-q)*(H+2)+4*p+2*A0-om*(K*(4+H)+2*p-q*H)+K1*(4+H)+g*H/p,
      b0=(Om*C*(K+1)+C*K1)/2,b1=-(Om*p*q+q*A0+om*(K-1)-K1-g),h0=Om*C*(4+g)-4*C*q/p,h1=-2*(Om*p*g+g*A0+2*om*q-4*q+2*g/p))
def xcoef(n):
    """for (j,k) = (3,4), (4,3): coefficients of Y_2k^2+Y_2'k'^2, Y_2k Y_2'k', Y_2k'^2+Y_2'k^2, Y_2k' Y_2'k; base part and part of m3, m4"""
    c,s,p,q=n['c'],n['s'],n['p'],n['q']; o=[]
    for j,k in ((2,3),(3,2)):
        o.append((k,(2*c[0]*c[j]*c[1]**2,-2*(s[j]*(s[1]**2+s[k]**2)/s[0]+2*s[0]*s[j]*c[1]**2-2*s[k]/s[1]),2*c[1]*c[k]*c[0]**2,-2*(s[k]*(s[0]**2+s[j]**2)/s[1]+2*s[1]*s[k]*c[0]**2-2*s[j]/s[0])),
          (-c[0]*q/(p*c[j])*(3+c[1]**2+s[k]**2+2*c[j]**2),2/p*(s[0]*s[k]*(s[1]**2+s[k]**2+2*s[j]**2)-2*s[1]*s[j]),-c[1]*q/(p*c[k])*(3+c[0]**2+s[j]**2+2*c[k]**2),2/p*(s[1]*s[j]*(s[0]**2+s[j]**2+2*s[k]**2)-2*s[0]*s[k]))))
    return o
def variables(Y): return dict(u=Y[0][0],v=Y[3][3],z=Y[0][3],n0=Y[1][1]+Y[2][2]+Y[4][4]+Y[5][5],n1=Y[1][1]+Y[2][2]-Y[4][4]-Y[5][5],b=Y[1][1]-Y[2][2],bb=Y[4][4]-Y[5][5],ze=Y[1][4]+Y[2][5],xi=Y[1][4]-Y[2][5],de=Y[1][5]-Y[2][4],et=Y[1][5]+Y[2][4],k=Y[1][2],kk=Y[4][5])
def remainder(n,Y):
    r=blocks(n); y=variables(Y); q,p,K,c=n['q'],n['p'],n['K'],n['c']; sg=1/c[2]+1/c[3]; u,v=y['u'],y['v']
    t=r['a']*(u*u+v*v)+r['B']*u*v-r['G']*y['z']**2+r['N0']*y['n0']**2/4+r['N1']*y['n1']**2/4+r['Z']*y['ze']**2/2+r['X']*y['xi']**2/2+r['De']*y['de']**2/2+r['Et']*y['et']**2/2+r['b0']*(y['b']**2+y['bb']**2)+r['b1']*y['b']*y['bb']+r['h0']*(y['k']**2+y['kk']**2)+r['h1']*y['k']*y['kk']
    t+=q*sg/(2*p)*((c[0]+c[1])*(u+v)*y['n0']+(c[0]-c[1])*(u-v)*y['n1'])+q*(c[2]-c[3])/(p*K)*(u*(c[0]*y['b']-c[1]*y['bb'])+v*(c[0]*y['bb']-c[1]*y['b']))
    for k,a,m in xcoef(n):
        a=[x+w for x,w in zip(a,m)]; t+=a[0]*(Y[0][k-1]**2+Y[3][k+2]**2)+a[1]*Y[0][k-1]*Y[3][k+2]+a[2]*(Y[0][k+2]**2+Y[3][k-1]**2)+a[3]*Y[0][k+2]*Y[3][k-1]
    return t
def rem_direct(c,s,om,p,Y,m3=1):
    m=[c[0]/s[0],c[1]/s[1],-m3*s[3]/(p*c[2]),-m3*s[2]/(p*c[3])]; w=[2-om,om,om]*2; Yw=[[Y[i][j]*(w[i]+w[j])/2 for j in range(6)] for i in range(6)]; f=lambda A:V(c,s,A); add=lambda g:[[Y[i][j]+g*Yw[i][j] for j in range(6)] for i in range(6)]
    return sum((m[r]*Vr(c,s,Y,r) for r in range(4)),0)-(f(add(1))-f(add(-1)))/4
def ray():
    w=0.; wr=0.
    for _ in range(300):
        n=numbers(*point()); Y=sym(rng.normal(size=(6,6))); c,s=n['c'],n['s']; size=abs(V(c,s,Y))+1; w=max(w,abs(rem_direct(c,s,n['om'],n['p'],Y)-remainder(n,Y))/size)
        E=np.eye(6); G=np.array([[bil(lambda A:V(c,s,A),Y,sym(np.outer(E[i],E[j]))/2) for j in range(6)] for i in range(6)]); y=variables(Y); u,v,z=y['u'],y['v'],y['z']; C,K,p,q,J,g,S,R=[n[k] for k in 'C K p q J g S R'.split()]
        a0=c[0]*c[3]*Y[1,1]+c[0]*c[2]*Y[2,2]+c[1]*c[2]*Y[4,4]+c[1]*c[3]*Y[5,5]; a1=c[0]*c[3]*Y[4,4]+c[0]*c[2]*Y[5,5]+c[1]*c[2]*Y[1,1]+c[1]*c[3]*Y[2,2]; h=C+1-n['e']+(J+g)/2; chi=((s[0]+s[1])*S*y['ze']-(s[0]-s[1])*R*y['xi'])/2
        A,A1=(y['n0']+y['n1'])/2,(y['n0']-y['n1'])/2; cb,ch=(c[2]+c[3])/2,(c[2]-c[3])/2
        e=[G[0,0]-(C*K*u-(1+p*q)*v-a0),G[3,3]-(C*K*v-(1+p*q)*u-a1),G[0,3]-(h*z-chi),c[1]*a0-c[0]*a1-(-cb*(c[0]**2-c[1]**2)*A1+ch*((c[0]**2+c[1]**2)*y['bb']-2*C*y['b']))]
        for j,k in ((2,3),(3,2)): e+=[G[0,k-1]-c[0]*c[j]*(3+c[1]**2+s[k]**2)*Y[0,k-1]/2+(s[0]*s[j]*(s[1]**2+s[k]**2)-2*s[1]*s[k])*Y[3,k+2]/2,G[0,k+2]-c[1]*c[k]*(3+c[0]**2+s[j]**2)*Y[0,k+2]/2+(s[1]*s[k]*(s[0]**2+s[j]**2)-2*s[0]*s[j])*Y[3,k-1]/2]
        wr=max(wr,max(abs(x) for x in e)/(C*C*np.abs(Y).max()))
    say('blocks of the remainder near the ray, 300 points',w<1e-10,'%.1e'%w); say("equations of the rows 2, 2', 300 points",wr<1e-10,'%.1e'%wr)
    lo={}
    def low(k,v): lo[k]=min(lo.get(k,9e9),v)
    M=0
    while M<60000 and time.time()-T0<LIM*.5:
        n=numbers(*point()); r=blocks(n); C,p,J,q,S,R,K,g,e,D=[n[k] for k in 'C p J q S R K g e D'.split()]; aq=abs(q); M+=1; c,s=n['c'],n['s']
        low('C',C/4.636); low('C/p',1.2821/(C/p)); low('J/C',.0402*C/J); low('J/p',.0515*p/J); low('S^2',1.0123*J/(C*S*S+1e-300)); low('|q|',.01004/(aq+1e-99)); low('g, S^2, R^2',.0406/max(g,S*S,R*R)); low('K',1.0201/K)
        l=r['G']+.2*aq; low('l below',l/3.9); low('l above',4.09/l)
        if aq>1e-14:
            if q>0: low('N0, q>0',r['N0']*p/(7.9*q)); low('N1, q>0',r['N1']/(.58*C*S*S))
            else: low('N0, q<0',r['N0']/(3.9*C*aq)); low('N1, q<0',r['N1']/(.58*C*S*S+3.99*aq/p))
            if aq>1e-7: rho=(r['B']-r['G'])/(2*aq)-2*(1+1/p); low('rho above',.0741/max(rho,1e-9)); low('rho below',.0402/max(-rho,1e-9))
            low('a',r['a']/(2*aq*(1+1/p)))
            c12p,c12m=(c[0]+c[1])**2,(c[0]-c[1])**2; cp=(q/p)**2*c12p/r['N0']; cm=(q/p)**2*c12m/r['N1']; eb=(q*S*R/2)**2*c12p/(4*.07*C*p*p); f1=r['a']+(r['B']-l)/2-2*cp-eb; f2=r['a']-(r['B']-l)/2-2*cm-eb; low('u,v part (> 0, shown +1)',1+min(f1,f2)/aq if aq>1e-7 else 9.); low('cost n0',(.6557 if q>0 else .0793)*aq/cp); low('cost n1',(.0014 if q>0 else .0129)*aq/cm)
        low('zeta',r['Z']/(1.19*J)); low('xi',r['X']/(7.9*C)); low('de (> 0, shown +1)',1+r['De']); low('et',r['Et']/(7.9*C)); low('b',(r['b0']-abs(r['b1'])/2)/(1.97*C)); low('Y34',(r['h0']-abs(r['h1'])/2)/(7.9*C))
        for k,a,m in xcoef(n): low('X part',min((a[0]+m[0]-abs(a[1]+m[1])/2)/a[0],(a[2]+m[2]-abs(a[3]+m[3])/2)/a[2])/.76)
        j=2; L=l
        for j,k in ((2,3),(3,2)):
            k1=c[0]*c[j]*(3+c[1]**2+s[k]**2); k2=c[1]*c[k]*(3+c[0]**2+s[j]**2); b1=abs(s[0]*s[j]*(s[1]**2+s[k]**2)-2*s[1]*s[k]); b2=abs(s[1]*s[k]*(s[0]**2+s[j]**2)-2*s[0]*s[j]); D1,D2=2*c[0]*c[j]*c[1]**2,2*c[1]*c[k]*c[0]**2
            low('W',.0026/max(b1*b1/(8*k1*D1),b2*b2/(8*k2*D2),1e-99))
        kx=max(max(c[0]*c[j]*(3+c[1]**2+s[k]**2),c[1]*c[k]*(3+c[0]**2+s[j]**2)) for j,k in ((2,3),(3,2)))/(8*C**1.5*np.sqrt(K)); bx=.2014*(c[0]+c[1])/(8*np.sqrt(C)); low('E1, E2',.2674/(kx+bx))
        x1=4.09*(s[0]+s[1])**2*S*S/(4*.595*J); x2=4.09*J*R*R/(4*3.95*C); chi=np.sqrt(x1)+np.sqrt(x2); C1=C-.0225; low('chi/(C-.0225)',.515*C1/chi); low('chi^2/4(C-.0225)',.305*4*C1/chi**2); low('1.44/(C-.0225)',.3125*C1/1.44)
        k5=.68+.0101*C; ch=(c[2]-c[3])/2; cx=.0145*C; cb=(c[2]+c[3])/2; lhs=cb*np.sinh(n['d'])*np.sinh(np.arccosh(c[0])+np.arccosh(c[1])); low('last step, v',(c[0]*C-c[1]*k5-cx)/lhs/3.8); low('last step, u',(c[1]*C-c[0]*k5-cx)/lhs/3.8); low('ch term',cx/(ch*np.sqrt(2)*(c[0]**2+c[1]**2)*np.sqrt(4.09*2.15/(1.9*C))/2+1e-99))
    bad=[k for k,v in lo.items() if v<1-1e-9]; say('constants near the ray, %d points; each quotient must be at least 1'%M,not bad,str(bad)); print('   '+', '.join('%s %.3f'%(k,v) for k,v in lo.items()))
    form()
IX=[(i,j) for i in range(6) for j in range(i,6)]
def gram(f):
    """matrix of a quadratic form in the 21 entries of Y"""
    E=[]
    for i,j in IX: Y=[[arb(0)]*6 for _ in range(6)]; Y[i][j]=Y[j][i]=arb(1); E.append(Y)
    d=[f(e) for e in E]; M=[[None]*21 for _ in range(21)]
    for a in range(21):
        M[a][a]=d[a]
        for b in range(a+1,21): M[a][b]=M[b][a]=(f([[x+y for x,y in zip(r,s)] for r,s in zip(E[a],E[b])])-d[a]-d[b])/2
    return M
def test_form(X,m3=1):
    X=[arb(float(x)) for x in X]; c=[x.cosh() for x in X]; s=[x.sinh() for x in X]; C,p,q=c[0]*c[1],s[0]*s[1],s[2]*s[3]; J=(s[0]-s[1])**2; g=s[2]**2+s[3]**2; om=4*q/p if q>0 else arb(0); aq=q if q>0 else -q; l=4+2*g+4*q/p-om*(4+s[0]**2+s[1]**2+g)+aq/5
    k=[arb(v)*arb('.999') for v in ('.595','1.9','7.9','3.95','.76')]
    def f(Y):
        t=rem_direct(c,s,om,p,Y,m3)+l*(Y[0][3]**2-Y[0][0]*Y[3][3])-k[0]*J*(Y[1][4]+Y[2][5])**2-k[1]*C*((Y[1][1]-Y[2][2])**2+(Y[4][4]-Y[5][5])**2)-k[2]*C*(Y[1][2]**2+Y[4][5]**2)-k[3]*C*(Y[1][4]-Y[2][5])**2
        for j,i in ((2,3),(3,2)): t-=k[4]*2*C*(c[1]*c[j]*(Y[0][i-1]**2+Y[3][i+2]**2)+c[0]*c[i]*(Y[0][i+2]**2+Y[3][i-1]**2))
        return t
    return check5.posdef(gram(f),21)
def form():
    old=ctx.prec; ctx.prec=300; n=b=0; fixed=[(1.5,1.3,.1,.1),(1.5,1.3,.199999,1e-7),(1.5,1.3,.1,-.0999),(1.5,1.4,.1,-.09),(2,1.8,.1,.1),(2,1.98,.02,-.0199),(4,3.8,.15,.05),(4,3.8,.1,-.0999),(4,3.98,.01,.009),(1.75,1.7,.03,.0199),(3,2.99,.1,-.0901)]
    while (fixed or n+b<150) and time.time()-T0<LIM*.95:
        X=fixed.pop(0) if fixed else point()[:4]
        if abs(X[3])<1e-9 or X[0]-X[1]<1e-9 or X[2]+X[3]<1e-10: continue
        if test_form(X): n+=1
        else: b+=1; print('   not positive at',X)
    say('main inequality near the ray, ball arithmetic: positive at %d points, not at %d'%(n,b),n>10 and b==0)
    say('control: without the multipliers m3, m4 it fails',not any(test_form(X,0) for X in ((1.5,1.3,.1,.1),(2,1.98,.01,.0099),(2,1.98,.02,-.0199)))); ctx.prec=old
if __name__=='__main__':
    main(); print('RESULT check_text','PASSED' if ok else 'FAILED','%.0f s'%(time.time()-T0)); sys.exit(0 if ok else 1)
