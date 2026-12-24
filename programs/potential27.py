"""The closed form of the potential against its definition (floating point, random points; a test).
The 27 of e6(6) is built from SL(6) x SL(2), the embedding tensor is a symmetric matrix Y, and V = (5 tr X_M X_N + tr X_M M^-1 X_N^t M) M^MN / 30.
Two points fix the sign conventions (reflections of the six axes, which change Y by an orthogonal matrix); the third point is the test."""
import sys, numpy as np, itertools, time; t0=time.time()
rng=np.random.default_rng(5+int(sys.argv[1]) if len(sys.argv)>1 else 5); E=[(1,2),(1,3),(1,4),(3,4),(2,4),(2,3)]; ed={e:i for i,e in enumerate(E)}   # star edges 0,1,2 ; partners 3,4,5
L2=list(itertools.combinations(range(6),2)); ix={}
for k,(i,j) in enumerate(L2): ix[i,j]=(k,1); ix[j,i]=(k,-1)
def eps(p):
    p=list(p)
    if len(set(p))<len(p): return 0
    s=1
    for i in range(len(p)):
        for j in range(i): s*= -1 if p[j]>p[i] else 1
    return s
E6=np.zeros((6,)*6)
for p in itertools.permutations(range(6)): E6[p]=eps(p)
# vectors (z_ij | z^{k alpha}); sl6: dz_ij=-L^k_i z_kj - L^k_j z_ik ; dz^{ka}=L^k_l z^{la}
def sl6(L):
    A=np.zeros((27,27))
    for (i,j),(k,s) in ix.items():
        if s<0: continue
        for l in range(6):
            for (a,b,v) in ((l,j,-L[l,i]),(i,l,-L[l,j])):
                if a!=b: q,t=ix[a,b]; A[k,q]+=t*v
    for a in range(2): A[np.ix_(15+a+2*np.arange(6),15+a+2*np.arange(6))]=L
    return A
def three(S):  # S[i,j,k,b] antisymmetric; dz_ij=S_ijkb z^kb ; dz^{ka}= c * (1/6) eps^{klmnpq}eps^{ab} S_npqb z_lm (l<m doubled)
    A=np.zeros((27,27)); dual=np.einsum('klmnpq,npqb->klmb',E6,S)/6; ep=np.array([[0,1],[-1,0]]); dual=np.einsum('klmb,ab->klma',dual,ep)
    for k,(i,j) in enumerate(L2):
        for m in range(6):
            for b in range(2): A[k,15+2*m+b]=S[i,j,m,b]; A[15+2*m+b,k]=dual[m,i,j,b]
    return A
def asym(tr,b,v=1.):
    S=np.zeros((6,6,6,2))
    for p in itertools.permutations(range(3)): S[tr[p[0]],tr[p[1]],tr[p[2]],b]=eps(p)*v
    return S
# closure test: commutator of two three-forms must be in sl6+sl2 : check via cubic invariant instead: d(z,z,z)=Pf-type
def cubic(z):
    A=np.zeros((6,6))
    for (i,j),(k,s) in ix.items(): A[i,j]=s*z[k]
    B=z[15:].reshape(6,2); return np.einsum('ijklmn,ij,kl,mn',E6,A,A,A)/48, B[:,0]@A@B[:,1]
def tg(u):
    o=[v for v in (1,2,3,4) if v!=u]; f=sorted(ed[tuple(sorted(p))] for p in itertools.combinations(o,2)); st=sorted(ed[tuple(sorted((u,v)))] for v in o)
    A=three(asym(f,0)); B=three(asym(st,1)); 
    for sg in (1,-1):
        M=A+sg*B
        if np.abs(M-M.T).max()<1e-12: return M
ts=[tg(u) for u in (1,2,3,4)]; print('symmetric generators found',all(t is not None for t in ts),'commute',max(np.abs(a@b-b@a).max() for a in ts for b in ts),'spectrum',np.unique(np.round(np.linalg.eigvalsh(ts[0]),6)))
z=rng.normal(size=27); h=1e-5; d0=np.array(cubic(z)); g=[(np.array(cubic(z+h*(t@z)))-np.array(cubic(z-h*(t@z))))/(2*h) for t in ts]; print('ratio of the two cubic terms fixed by invariance',[float(-a[0]/a[1]) for a in g])
def V(x,Y):
    w,U=np.linalg.eigh(sum(v*t for v,t in zip(x,ts))); Li=(U*np.exp(-w))@U.T; Lm=(U*np.exp(w))@U.T; X=np.zeros((27,27,27))
    for (i,j),(k,s) in ix.items():
        if s>0: L=np.zeros((6,6)); L[i]+=Y[j]; L[j]-=Y[i]; X[k]=sl6(L)      # generator Lambda^k_l = delta^k_i Y_jl - (i<->j)
    return Lm,Li,X
def pot(x,Y,s1):
    Lm,Li,X=V(x,Y); A,B=(Lm,Li) if s1>0 else (Li,Lm)
    T=np.einsum('ab,bcd->acd',A,np.array([A.T@m@B.T for m in X]) if 0 else np.array([B@m@A for m in X]))
    return (5*np.einsum('abc,acb',T,T)+np.einsum('abc,abc',T,T))/30
def Q(x,Y):   # closed form of the paper; x = X/2; planes 2,3,4 -> 0,1,2; the axis i' has the index i+3
    c,s=np.cosh(2*x),np.sinh(2*x); P=c.prod(); pi=s.prod(); S=(s*s).sum(); v=0
    for r in range(3): y,q,zz=Y[r,r],Y[r+3,r+3],Y[r,r+3]; v+=P*(y*y+q*q)-2*pi*y*q+(2+S)*zz**2-2*(y*q-zz**2)
    for u in range(3):
        i,j=[k for k in range(3) if k!=u]; a,b,d,e=Y[i,j],Y[i+3,j+3],Y[i,j+3],Y[j,i+3]; C1,C2,S1,S2=c[0]*c[u+1],c[i+1]*c[j+1],s[0]*s[u+1],s[i+1]*s[j+1]; g2=s[i+1]**2+s[j+1]**2; g1=s[0]**2+s[u+1]**2
        zz=Y[i,i+3]*Y[j,j+3]; v+=C1*(2+g2)*(a*a+b*b)-2*S1*g2*a*b+C2*(2+g1)*(d*d+e*e)-2*S2*g1*d*e
        v-=2*C1*(Y[i,i]*Y[j,j]+Y[i+3,i+3]*Y[j+3,j+3]-a*a-b*b)+4*S1*(zz-d*e)+2*C2*(Y[i,i]*Y[j+3,j+3]+Y[j,j]*Y[i+3,i+3]-d*d-e*e)+4*S2*(zz-a*b)
    return v
pts=[(rng.normal(size=4)*.4,(lambda A:A+A.T)(rng.normal(size=(6,6)))) for _ in range(3)]
Ip=np.eye(6); print('x=0,Y=1: V',pot(np.zeros(4),Ip,1),'closed',Q(np.zeros(4),Ip))
best=[]
for s1 in (1,-1):
    v=np.array([pot(x,Y,s1) for x,Y in pts[:2]])
    for fl in itertools.product((1,-1),repeat=5):
        f=np.array((1,)+fl)
        for xs in ((1,1,1,1),(1,1,1,-1)):
            q=np.array([Q(x*np.array(xs),Y*np.outer(f,f)) for x,Y in pts[:2]]); r=v/q
            if abs(r[0]/r[1]-1)<1e-9: best.append((s1,fl,xs,r[0]))
print('matches',len(best),best[:3])
if best:
    s1,fl,xs,r=best[0]; f=np.array((1,)+fl); x,Y=pts[2]; print('third point ratio/ratio-1',pot(x,Y,s1)/Q(x*np.array(xs),Y*np.outer(f,f))/r-1)
print('%.2f s'%(time.time()-t0))
good=bool(best) and abs(pot(x,Y,s1)/Q(x*np.array(xs),Y*np.outer(f,f))/r-1)<1e-9; print('RESULT potential27','PASSED' if good else 'FAILED'); sys.exit(0 if good else 1)
