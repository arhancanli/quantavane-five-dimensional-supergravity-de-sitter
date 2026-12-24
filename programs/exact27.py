"""Exact comparison (integers and fractions only) of the closed form of V (proposition in Section 2.2 of the paper) with its definition by 27 x 27 matrices,
V(X) = (5 tr X_M X_N + tr X_M M^-1 X_N^t M) M^MN / 30, M = exp(sum X_r t_r), X_M the generators of the gauge algebra.  E6(6) is built from its cubic form.
The t_r have a common orthogonal eigenbasis with integer entries.  In it every coefficient of exp(k.X) Y_a Y_b is a finite sum of rational numbers,
so nothing is sampled and nothing is rounded.  Then the table of V in check5.py is compared with the closed form in the same way.
The formula is even in X, so the sign of X in M does not matter.  Usage: python exact27.py   (exit code 0 only if everything agrees; about a second)"""
import sys, itertools, time
from fractions import Fraction as Fr
from math import lcm
import numpy as np
T0=time.time()
def sgn(p):
    s=1
    for i in range(len(p)):
        for j in range(i):
            if p[j]==p[i]: return 0
            if p[j]>p[i]: s=-s
    return s
L2=list(itertools.combinations(range(6),2)); IX={ij:k for k,ij in enumerate(L2)}
def aix(i,j): return (IX[i,j],1) if i<j else (IX[j,i],-1)
B=lambda k,a:15+2*k+a
# cubic form I = Pf(A) + B1^t A B2, as symmetric polarised integer tensor d (6 I = d z z z)
d=np.zeros((27,)*3,dtype=np.int64)
def addd(ms,c):
    for p in itertools.permutations(ms): d[p]+=c
for p in itertools.permutations(range(6)):
    if p[0]<p[1] and p[2]<p[3] and p[4]<p[5] and p[0]<p[2]<p[4]: addd((IX[p[0],p[1]],IX[p[2],p[3]],IX[p[4],p[5]]),sgn(p))
for i in range(6):
    for j in range(6):
        if i!=j: k,s=aix(i,j); addd((B(i,0),k,B(j,1)),s)
def keeps(m): e=np.einsum('am,abc->mbc',m,d); return not (e+e.transpose(1,0,2)+e.transpose(1,2,0)).any()
def sl6(Lm):   # dA = -L^t A - A L, dB = L B
    A=np.zeros((27,27),dtype=np.int64)
    for k,(i,j) in enumerate(L2):
        for l in range(6):
            for a,b,v in ((l,j,-Lm[l,i]),(i,l,-Lm[l,j])):
                if a!=b and v: q,s=aix(a,b); A[k,q]+=s*v
    for a in range(2):
        for k in range(6):
            for l in range(6): A[B(k,a),B(l,a)]+=Lm[k,l]
    return A
def three(S,b,s2):   # dA_ij = S_ijk B^kb ; dB^{k,1-b} = s2 * eps^{klmnpq} S_npq A_lm (ordered triples, pairs)
    A=np.zeros((27,27),dtype=np.int64); (x,y,z)=S
    for p in itertools.permutations(S):
        if p[0]<p[1]: A[IX[p[0],p[1]],B(p[2],b)]+=sgn([S.index(v) for v in p])
    rest=[v for v in range(6) if v not in S]
    for p in itertools.permutations(rest):
        if p[1]<p[2]: A[B(p[0],1-b),IX[p[1],p[2]]]+=s2*sgn(list(p)+list(S))
    return A
E4=[(1,2),(1,3),(1,4),(3,4),(2,4),(2,3)]; ax={e:i for i,e in enumerate(E4)}
def gens():
    out=[]
    for r in (1,2,3,4):
        o=[v for v in (1,2,3,4) if v!=r]; tri=tuple(sorted(ax[tuple(sorted(e))] for e in itertools.combinations(o,2))); st=tuple(sorted(ax[tuple(sorted((r,v)))] for v in o)); f=[]
        for a,b,c in itertools.product((1,-1),repeat=3):
            m=three(tri,0,a)+c*three(st,1,b)
            if (m==m.T).all() and keeps(m): f.append(m)
        assert len(f)==1,(r,len(f)); out.append(f[0])
    return out
ts=gens(); I=np.eye(27,dtype=np.int64)
assert all((a@b==b@a).all() for a in ts for b in ts) and all((t@t@t==t).all() and np.trace(t@t)==12 and np.trace(t)==0 for t in ts) and all(np.trace(ts[i]@ts[j])==0 for i in range(4) for j in range(i))
rng=np.random.default_rng(1); m=rng.integers(-3,4,(6,6)); m[5,5]=-(np.trace(m)-m[5,5]); assert keeps(sl6(m))
# common eigenbasis
basis=[]; 
for w in itertools.product((1,0,-1),repeat=4):
    Q=I.copy(); den=1
    for t,v in zip(ts,w): Q=Q@((t@t+v*t) if v else (I-t@t)); den*=2 if v else 1
    if not Q.any(): continue
    vs=[]
    for col in Q.T:
        x=[Fr(int(v)) for v in col]
        for u in vs:
            c=sum(a*b for a,b in zip(x,u))/sum(a*a for a in u); x=[a-c*b for a,b in zip(x,u)]
        if any(x): l=lcm(*[a.denominator for a in x]); vs.append([a*l for a in x])
    from math import gcd
    for u in vs: g=gcd(*[int(a) for a in u]); basis.append((w,[int(a)//g for a in u]))
assert len(basis)==27; W=[w for w,_ in basis]; U=np.array([u for _,u in basis],dtype=np.int64); n=(U*U).sum(1); assert (U@U.T==np.diag(n)).all()
print('norms',sorted(set(n.tolist())),'weights',len(set(W)),flush=True)
PQ=[(i,j) for i in range(6) for j in range(i,6)]; YI={p:k for k,p in enumerate(PQ)}
X=np.zeros((27,27,27,21),dtype=np.int64)
for (i,j),k in YI.items(): pass
for (i,j),M in IX.items():
    for (a,b),y in YI.items():
        Y=np.zeros((6,6),dtype=np.int64); Y[a,b]=Y[b,a]=1; Lm=np.zeros((6,6),dtype=np.int64); Lm[i]+=Y[j]; Lm[j]-=Y[i]; assert np.trace(Lm)==0; X[M,:,:,y]=sl6(Lm)
T=np.einsum('aM,bP,MPQy,cQ->abcy',U,U,X,U,optimize=True)   # T_abc = u_a^M u_b (X_M) u_c , to be divided by sqrt(n_a n_b n_c)
LN=lcm(*[int(v) for v in n])**3; DEF={}
nz=np.argwhere(np.abs(T).sum(3)>0)
for a,b,c in nz:
    f=LN//int(n[a]*n[b]*n[c]); x=T[a,b,c]; k=tuple(W[a][r]+W[b][r]-W[c][r] for r in range(4)); G=DEF.setdefault(k,np.zeros((21,21),dtype=np.int64)); G+=f*np.outer(x,x)
    y=T[a,c,b]
    if y.any(): k=W[a]; G=DEF.setdefault(k,np.zeros((21,21),dtype=np.int64)); G+=5*f*np.outer(x,y)
DEF={k:G+G.T for k,G in DEF.items() if (G+G.T).any()}   # matrix of 2*30*LN*V
print('definition: exponents',len(DEF),'largest degree',max(max(map(abs,k)) for k in DEF),'largest entry',max(int(np.abs(G).max()) for G in DEF.values()),'%.1f s'%(time.time()-T0),flush=True)
# closed form, typed from Proposition 4 of the paper: list of (coefficient, factors, entry, entry)
A=lambda i,j:(min(i,j),max(i,j)); Ap=lambda i,j:(min(i,j)+3,max(i,j)+3); Bz=lambda i,j:(i,j+3)
def closed():
    t=[]; add=lambda k,f,x,y:t.append((k,f,x,y)); P=['c2','c3','c4']; vp=['s2','s3','s4']
    for G in (A,Ap):
        for i in range(3): add(1,['c1']+P,G(i,i),G(i,i))
    for l in range(3):
        i,j=[v for v in range(3) if v!=l]; cl,sl,ci,cj,si,sj='c%d'%(l+2),'s%d'%(l+2),'c%d'%(i+2),'c%d'%(j+2),'s%d'%(i+2),'s%d'%(j+2); a,ap,dd,ee=A(i,j),Ap(i,j),Bz(i,j),Bz(j,i); zi,zj=Bz(i,i),Bz(j,j)
        for G,aa in ((A,a),(Ap,ap)): add(4,['c1',cl],aa,aa); add(1,['c1',cl,si,si],aa,aa); add(1,['c1',cl,sj,sj],aa,aa); add(-2,['c1',cl],G(i,i),G(j,j))
        for q in (si,sj): add(-2,['s1',sl,q,q],a,ap)
        add(-4,['s1',sl],zi,zj); add(4,['s1',sl],dd,ee)
        for x in (dd,ee): add(1,['s1','s1',ci,cj],x,x); add(4,[ci,cj],x,x); add(1,[ci,cj,sl,sl],x,x)
        add(-2,['s1','s1',si,sj],dd,ee); add(-2,[si,sj,sl,sl],dd,ee); add(-2,[ci,cj],A(i,i),Ap(j,j)); add(-2,[ci,cj],A(j,j),Ap(i,i)); add(-4,[si,sj],zi,zj); add(4,[si,sj],a,ap)
    for i in range(3):
        z=Bz(i,i); add(-2,['s1']+vp,A(i,i),Ap(i,i)); add(1,['s1','s1'],z,z); add(4,[],z,z); add(-2,[],A(i,i),Ap(i,i))
        for q in vp: add(1,[q,q],z,z)
    return t
def laurent(f):
    P={(0,0,0,0):Fr(1)}
    for x in f:
        r=int(x[1])-1; N={}
        for k,v in P.items():
            for e,h in ((1,1),(-1,1 if x[0]=='c' else -1)): q=k[:r]+(k[r]+e,)+k[r+1:]; N[q]=N.get(q,0)+v*h/2
        P=N
    return {k:v for k,v in P.items() if v}
def table(terms):
    G={}
    for k,f,x,y in terms:
        for q,v in laurent(f).items():
            M=G.setdefault(q,{}); i,j=YI[x],YI[y]
            for a,b in ((i,j),(j,i)): M[a,b]=M.get((a,b),0)+v*k
    G={q:{e:v for e,v in M.items() if v} for q,M in G.items()}; return {q:M for q,M in G.items() if M}     # matrix of 2*V
CL=table(closed())
def flip(G,f): return {q:{(a,b):v*f[PQ[a][0]]*f[PQ[a][1]]*f[PQ[b][0]]*f[PQ[b][1]] for (a,b),v in M.items()} for q,M in G.items()}
DF={k:{(int(a),int(b)):Fr(int(G[a,b])) for a,b in np.argwhere(G)} for k,G in DEF.items()}
fac=None; hits=[]
k0=(0,0,0,0)
for e4 in (1,-1):
    D4={(k[0],k[1],k[2],e4*k[3]):M for k,M in DF.items()}
    if set(D4)!=set(CL): print('X4 sign',e4,': sets of exponents differ'); continue
    q=next(iter(CL)); (a,b)=next(e for e in CL[q] if e[0]==e[1]); fac=D4[q].get((a,b),Fr(0))/CL[q][a,b]
    for s in itertools.product((1,-1),repeat=5):
        f=(1,)+s; C=flip(CL,f)
        if all(D4[k]=={e:v*fac for e,v in C[k].items()} for k in C): hits.append((e4,f))
print('closed form against definition: factor of (30 V) =',fac/LN,'; equal as polynomials for (sign of X4, reflections):',hits[:4],'number',len(hits),'PASSED' if hits else 'FAILED','%.1f s'%(time.time()-T0),flush=True)
# control: the closed form with one coefficient changed (4 to 5 in one term) must not agree for any choice of signs
bad=closed(); n0=next(i for i,t in enumerate(bad) if t[0]==4); bad[n0]=(5,)+bad[n0][1:]; CB=table(bad); found=0
for e4 in (1,-1):
    D4={(k[0],k[1],k[2],e4*k[3]):M for k,M in DF.items()}
    for s in itertools.product((1,-1),repeat=5):
        C=flip(CB,(1,)+s); found+=set(C)==set(D4) and all(D4[k]=={e:v*fac for e,v in C[k].items()} for k in C)
print('control, one coefficient changed: number of agreements',found,'(must be 0)')
if True:   # the table of check5.py, exact fractions, against the closed form
    import check5
    # coordinates of check5: Y = sum co_a * e_a ; co = linear in Y
    co=np.zeros((21,21),dtype=object); h=Fr(1,2)
    for s in range(3): co[s][YI[s,s]]=h; co[s][YI[s+3,s+3]]=h; co[s+3][YI[s,s]]=h; co[s+3][YI[s+3,s+3]]=-h; co[s+6][YI[s,s+3]]=Fr(1)
    for u,(i,j) in enumerate(((1,2),(0,2),(0,1))):
        for q,(x,y,g) in enumerate((((i,j),(i+3,j+3),1),((i,j),(i+3,j+3),-1),((i,j+3),(j,i+3),1),((i,j+3),(j,i+3),-1))): co[9+3*q+u][YI[x]]=h; co[9+3*q+u][YI[y]]=h*g
    R={}
    for (a,b),P in check5.GR.items():
        for k,v in P.items():
            v=Fr(int(v.p),int(v.q)); M=R.setdefault(k,{})
            for i in range(21):
                if not co[a][i]: continue
                for j in range(21):
                    if co[b][j]: M[i,j]=M.get((i,j),0)+2*v*co[a][i]*co[b][j]
    R={k:{e:v for e,v in M.items() if v} for k,M in R.items()}; R={k:M for k,M in R.items() if M}
    print('RESULT table of check5.py = closed form of the paper, exact:',R==CL,'%.1f s'%(time.time()-T0))
ok=bool(hits) and found==0 and R==CL; print('RESULT ALL CHECKS PASSED' if ok else 'RESULT FAILED'); sys.exit(0 if ok else 1)
