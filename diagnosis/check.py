"""Recalculations behind README.md (diagnosis as a measurement).
Run: python3 -I check.py      needs numpy and scipy only, about a minute.
Published inputs are typed in below; each is a row in numbers.tsv."""
from itertools import product, combinations
from math import comb, sqrt
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import norm, chi2

def head(t): print("\n== " + t)

# ------------------------------------------------------------------ 1. kappa
head("1. Reliability: DSM-5 field trials")
def pooled(rows):
    k = np.array([r[0] for r in rows]); se = np.array([(r[2]-r[1])/3.92 for r in rows])
    w = 1/se**2; m = (w*k).sum()/w.sum(); q = (w*(k-m)**2).sum()
    return m, q, chi2.sf(q, len(rows)-1)
sites = {
 "major depression (published pooled 0.28)": [(.27,.11,.43),(.25,.13,.36),(.42,.26,.55),(.13,-.06,.30)],
 "bipolar I (0.56)": [(.73,.57,.85),(.27,.08,.44)],
 "borderline (0.54)": [(.75,.55,.88),(.34,.18,.51)],
 "schizophrenia (0.46)": [(.50,.33,.64),(.39,.15,.58)],
 "PTSD (0.67)": [(.63,.48,.75),(.69,.59,.78)]}
for d, r in sites.items():
    m, q, p = pooled(r)
    print(f"{d:42s} inverse-variance pool {m:.2f}  sites differ: Q={q:.1f} p={p:.4f}")
print("  (intervals read as symmetric, so these p values are approximate)")
# chance that a second clinician agrees, given that the first made the diagnosis
second = lambda k, p: p + k*(1-p)
prev = np.mean([.37,.36,.28,.19])
print(f"major depression: mean site prevalence {prev:.2f}; second clinician agrees with a first 'yes': "
      f"DSM-5 kappa .28 -> {second(.28,prev):.0%}, SCID retest .64 at 31% -> {second(.64,.31):.0%}, "
      f"no skill -> {prev:.0%}")
print(f"PTSD .67 at 44% -> {second(.67,.44):.0%}")
for k in (.20,.35): print(f"  at kappa {k:.2f}: {second(k,prev):.0%}")
print("kappa and rarity. If the first clinician says yes, chance that the second does (kappa .28 / .60):")
for q in (.30,.05,.01): print(f"  {q:.0%} have it: {second(.28,q):.0%} / {second(.60,q):.0%}; no skill {q:.0%}; overall agreement at .28: {1-2*q*(1-q)*.72:.1%}")
print("the same two clinicians, each catching 80% of cases and clearing 95% of others, independent errors:")
def kap(q,se=.80,sp=.95):
    y=q*se+(1-q)*(1-sp); return q*(1-q)*(se+sp-1)**2/(y*(1-y))
print("  "+", ".join(f"{q:.0%} have it -> kappa {kap(q):.2f}" for q in (.5,.3,.05,.01)))
x=brentq(lambda a: kap(prev,a,a)-.28,.55,.99); print(f"clinicians right {x:.0%} of the time on cases and on others alike would give .28 at this rate")
counts = dict(very_good=5, good=9, questionable=6, unacceptable=3); n = sum(counts.values())
print(f"diagnoses with precise estimates: {n}; at or above .40: {counts['very_good']+counts['good']} "
      f"({(counts['very_good']+counts['good'])/n:.0%}); at or above .60: 5 ({5/n:.0%})")
vg = dict(PTSD=.67, somatic=.61, major_neurocognitive=.78, autism=.69, ADHD=.61)
print("at or above the DSM-III bar of .70:", [d for d,k in vg.items() if k>=.7])

# --------------------------------------------------------------- 2. profiles
head("2. Symptom profiles: counts allowed by the criteria")
atleast = lambda n,k: sum(comb(n,i) for i in range(k,n+1))
print("major depression, 5 of 9 with one of two core symptoms:", atleast(9,5)-atleast(7,5))
print("PTSD DSM-IV:", atleast(5,1)*atleast(7,3)*atleast(5,2))
print("PTSD DSM-5: ", atleast(5,1)*atleast(2,1)*atleast(7,2)*atleast(6,2))
prof = [frozenset(i for i,b in enumerate(x) if b) for x in product((0,1),repeat=9)
        if sum(x)>=5 and (x[0] or x[1])]
print("major depression: fewest shared criteria between two patients:",
      min(len(a&b) for a,b in combinations(prof,2)))
print("PTSD DSM-5: fewest shared: 0 (each cluster needs at most half of its symptoms:",
      all((2*k<=n) for n,k in ((5,1),(2,1),(7,2),(6,2))), ")")
print(f"PTSD, 2023 data: {1935/3511:.1%} of 3,511 had a pattern nobody else had")
print(f"STAR*D: {501/3703:.1%} had a pattern nobody else had; the top profile (no symptom over the cut) = "
      f"{.0178*3703:.0f} people")

head("2b. How many profiles would ONE cause plus ordinary noise give?")
mean = np.array([2.14,2.00,1.83,1.69,1.69,1.42,1.37,1.16,1.05,.90,.74,.44])
sd   = np.array([.83,1.15,1.00,.82,1.11,1.22,1.25,1.22,1.00,.97,.85,.83])
z = (mean-1.5)/sd
shift = brentq(lambda c: norm.cdf(z+c).sum()-6.03, -2, 2); thr = z+shift
print(f"symptom rates rebuilt from published means and SDs, shift {shift:+.2f} to match mean count 6.03:",
      np.round(norm.cdf(thr),2))
g, w = np.polynomial.hermite_e.hermegauss(61); w = w/w.sum()
def sd_sum(l):
    P = norm.cdf((thr[:,None]+l*g)/sqrt(1-l*l)); m=P.sum(0)
    return sqrt((w*((P*(1-P)).sum(0)+m**2)).sum()-((w*m).sum())**2)
lam = brentq(lambda l: sd_sum(l)-2.75, .01,.95)
print(f"single common factor, equal loading {lam:.2f} chosen to match SD 2.75 of the symptom count")
rng = np.random.default_rng(1)
U=[];S=[];T=[]
for _ in range(500):
    f=rng.standard_normal((3703,1)); e=rng.standard_normal((3703,12))
    x=(lam*f+sqrt(1-lam**2)*e+thr>0)@(1<<np.arange(12))
    c=np.unique(x,return_counts=True)[1]; U.append(len(c));S.append((c==1).sum());T.append(c.max()/3703)
q=lambda a:"%.0f (95%% range %.0f to %.0f)"%(np.mean(a),*np.percentile(a,[2.5,97.5]))
print("one-cause world, 3,703 people: distinct profiles",q(U),"| observed 1,030")
print("                               held by one person",q(S),"| observed 501")
print(f"                               commonest profile {np.mean(T):.1%} | observed 1.8%")
def count(load,th,reps=60):
    c=[]
    for _ in range(reps):
        x=(load*rng.standard_normal((3703,1))+np.sqrt(1-load**2)*rng.standard_normal((3703,12))+th>0)@(1<<np.arange(12)); c.append(len(np.unique(x)))
    return np.mean(c)
uneven=np.tile([lam-.2,lam,lam+.2],4)
print("same with uneven loadings %.0f; with rates not shifted %.0f; no common cause at all %.0f; one strong cause (loading .8) %.0f"
      %(count(uneven,thr),count(np.full(12,lam),z),count(np.zeros(12),thr),count(np.full(12,.8),thr)))

# --------------------------------------------------------------- 3. stability
head("3. Stability and course")
fp=[1603,1705,317,164,253,9412,457,573]
print("first-episode meta-analysis, patients by diagnosis add to", sum(fp))
N=470
for d,b,y10,ppv,sens in (("schizophrenia spectrum",.296,234,.892,.530),("bipolar",.211,113,.778,.681),("psychotic depression",.170,52,.450,.692)):
    kept=b*N*ppv
    print(f"Suffolk {d}: about {b*N:.0f} at first, {kept:.0f} kept; {y10} at 10 y; share of the 10-y group found at first "
          f"{kept/y10:.0%} (printed {sens:.0%}); missed at first {y10-kept:.0f}")
print(f"AESOP-10 same ICD diagnosis {240/403:.1%}; same DSM diagnosis {223/403:.1%}")
hi=dict(recovery=(.27,.14),remission=(.34,.25),education=(.10,.06),employed=(.18,.09),assistance=(.24,.13),
 role=(.22,.11),independent=(.11,.10),social=(.23,.06),disability=(.15,.07),cognition=(.15,.17))
print("20-year outcome variance explained, DSM diagnosis: "+", ".join(f"{k} {v[1]:.0%}" for k,v in hi.items()))
print(f"  mean over these ten: DSM {np.mean([v[1] for v in hi.values()]):.1%}, five dimensions {np.mean([v[0] for v in hi.values()]):.1%}")
print(f"Dunedin: any disorder by 45 {869/1013:.0%}; of those, more than one kind {737/869:.0%}")

# --------------------------------------------------------------- 4. p factor
head("4a. Exact: a network and a common cause that no survey can tell apart")
b=np.array([-1.5,-1.7,-1.3,-1.9,-1.6,-1.8,-1.4,-2.0,-1.5]); wt=.42
X=np.array(list(product((0,1),repeat=9)))
s=X.sum(1); net=np.exp(X@b+wt*s*(s-1)/2); net/=net.sum()          # nine symptoms, all pairs linked, no latent cause
t=np.linspace(-12,16,8001); a=b-wt/2
L=a[:,None]+sqrt(wt)*t                                              # latent cause t; symptoms independent given t
f=norm.pdf(t)*np.exp(np.logaddexp(0,L).sum(0)); f/=f.sum()
P=1/(1+np.exp(-L))
lat=np.array([(f*np.prod(np.where(x[:,None]==1,P,1-P),0)).sum() for x in X])
print(f"largest difference in the chance of any of the 512 symptom patterns: {abs(net-lat).max():.1e}")
mu=(f*t).sum(); print(f"(the matching cause has one hump: {int((np.diff(np.sign(np.diff(f[f>1e-9])))<0).sum())} peak, skew "
      f"{(f*(t-mu)**3).sum()/(f*(t-mu)**2).sum()**1.5:.2f}; if a bell shape were assumed instead, a survey could in principle object)")
m=net@X; C=(X*net[:,None]).T@X-np.outer(m,m); R=C/np.sqrt(np.outer(np.diag(C),np.diag(C)))
off=R[np.triu_indices(9,1)]; print(f"symptom correlations {off.min():.2f} to {off.max():.2f}, all positive")
k=X[:,0]==0; after=(net[k]@X[k])/net[k].sum()
on=X[:,0]==1; before=(net[on]@X[on])/net[on].sum()
print(f"people WITH symptom 1 have {before[1:].sum():.2f} of the other eight symptoms on average")
print(f"hold symptom 1 at zero in them: common cause -> stays {before[1:].sum():.2f}; network -> settles at {after[1:].sum():.2f} "
      f"({1-after[1:].sum()/before[1:].sum():.0%} fewer)")

head("4b. Simulated survey: positive direct links only, no common cause; fit the usual models")
rng=np.random.default_rng(7); p=12; grp=np.repeat([0,1,2],4)
W=np.zeros((p,p))
for i,j in combinations(range(p),2):
    W[i,j]=W[j,i]=rng.uniform(.10,.26) if grp[i]==grp[j] else rng.uniform(.01,.07)
K=np.eye(p)-W; assert np.linalg.eigvalsh(K).min()>0
Sg=np.linalg.inv(K); d=np.sqrt(np.diag(Sg)); Sg/=np.outer(d,d)
same=grp[:,None]==grp; iu=np.triu(np.ones((p,p),bool),1)
print(f"direct links: {int(iu.sum())}, all positive; correlations within group {Sg[iu&same].min():.2f} to {Sg[iu&same].max():.2f}, "
      f"between {Sg[iu&~same].min():.2f} to {Sg[iu&~same].max():.2f}")
def fit(S,kind):
    G=np.zeros((p,3)); G[np.arange(p),grp]=1
    M=np.ones((p,1)) if kind=="one" else G if kind=="corr" else np.c_[np.ones(p),G]
    idx=np.nonzero(M); nl=len(idx[0]); nf=M.shape[1]; pr=list(combinations(range(3),2)) if kind=="corr" else []
    ld=np.linalg.slogdet(S)[1]
    def un(v):
        A=np.zeros((p,nf)); A[idx]=v[:nl]; F=np.eye(nf)
        for (i,j),r in zip(pr,v[nl+p:]): F[i,j]=F[j,i]=r
        return A,F,v[nl:nl+p]
    def obj(v):
        A,F,u=un(v); Q=A@F@A.T+np.diag(u); 
        try: Lc=np.linalg.cholesky(Q)
        except np.linalg.LinAlgError: return 1e6,np.zeros_like(v)
        Qi=np.linalg.inv(Q); D=Qi@(Q-S)@Qi; gA=2*D@A@F; H=A.T@D@A
        return 2*np.log(np.diag(Lc)).sum()+np.trace(S@Qi)-ld-p, np.r_[gA[idx],np.diag(D),[2*H[i,j] for i,j in pr]]
    st=np.r_[np.where(idx[1]==0,.55,.35) if kind=="bi" else np.full(nl,.6),np.full(p,.5),np.full(len(pr),.4)]
    bd=[(-1.5,1.5)]*nl+[(.005,1.5)]*p+[(-.98,.98)]*len(pr)
    r=minimize(obj,st,jac=True,bounds=bd,method="L-BFGS-B",options=dict(maxiter=2000,ftol=1e-12,gtol=1e-7))
    return max(r.fun,0),len(st),un(r.x)
def indices(S,n,kind):
    F,k,par=fit(S,kind); x=F*(n-1); df=p*(p+1)//2-k
    x0=-np.linalg.slogdet(S)[1]*(n-1); d0=p*(p-1)/2
    return dict(chi=x,df=df,cfi=1-max(x-df,0)/max(x0-d0,x-df,1e-9),rmsea=sqrt(max(x-df,0)/(df*(n-1))),aic=x+2*k,bic=x+np.log(n)*k,par=par)
def omega_h(par): 
    A,F,u=par; return A[:,0].sum()**2/((A.sum(0)**2).sum()+u.sum())
def ecv(par): A=par[0]; return (A[:,0]**2).sum()/(A**2).sum()
F,k,par=fit(Sg,"bi"); print(f"whole population, bifactor: general loadings {par[0][:,0].min():.2f} to {par[0][:,0].max():.2f}, "
   f"omega-h {omega_h(par):.2f}, share of common variance {ecv(par):.0%}")
e=np.linalg.eigvalsh(Sg)[::-1]; print(f"first component takes {e[0]/p:.0%} of all variance, second {e[1]/p:.0%}")
res={m:[] for m in ("one","corr","bi")}; Lc=np.linalg.cholesky(Sg); n=1000; reps=200
for _ in range(reps):
    S=np.corrcoef(rng.standard_normal((n,p))@Lc.T,rowvar=False)
    for m in res: res[m].append(indices(S,n,m))
for m,name in (("one","one factor"),("corr","three correlated factors"),("bi","bifactor with p")):
    r=res[m]; print(f"{name:26s} median CFI {np.median([a['cfi'] for a in r]):.3f}  RMSEA {np.median([a['rmsea'] for a in r]):.3f}  "
      f"passes CFI>.95 and RMSEA<.06: {np.mean([a['cfi']>.95 and a['rmsea']<.06 for a in r]):.0%}")
for ix,better in (("chi",-1),("cfi",1),("aic",-1),("bic",-1)):
    print(f"bifactor beats three correlated factors on {ix}: {np.mean([better*(b_[ix]-c[ix])>1e-6 for b_,c in zip(res['bi'],res['corr'])]):.0%}")
A=np.array([a['par'][0][:,0] for a in res['bi']])
A*=np.sign(A.sum(1))[:,None]
cg=[abs(x@y)/sqrt(x@x*(y@y)) for x,y in zip(A[::2],A[1::2])]
print(f"p found in two separate samples: median congruence of loadings {np.median(cg):.3f}; omega-h median {np.median([omega_h(a['par']) for a in res['bi']]):.2f}")
print("same nested-model point: with three groups, a correlated-factors model whose factors share one higher factor")
print("is a special case of the bifactor model (specific loadings proportional), so bifactor chi-square cannot be worse.")
print(f"Dunedin published: bifactor chi-square lower by {1737.159-1652.586:.1f} on {1018-1012} df; CFI .962 -> .966")
