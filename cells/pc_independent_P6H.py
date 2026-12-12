# -*- coding: utf-8 -*-
"""pc_independent_P6H.py -- independent check of phase P6H (written by the checker, 09/10-12-2026).

Does NOT import p6h_* / p6g_* / pc_independent_P6* code.  JSON files of the phase are loaded as DATA only.
Verdict paths: Python int / fractions.Fraction, plus two small C programs (own code, embedded below, compiled with
gcc -O3 -fopenmp) that use only int64 / __int128 integer arithmetic; int64 bounds are proved with Python ints before
each run, and every reported extremum is re-evaluated from the definition with Fractions.

Sections (python3 pc_independent_P6H.py <section> ...):
  lower      exact re-evaluation of the two dual certificates of p6h_lower.json (Lemma W / Lemma R), thresholds of
             Theorems 3(c), 4(c), monotonicity of L(n); plus a numerical sanity test of the grid LP against the
             exact optimal gaps printed in the paper (tab_exact) at small n.
  selftest   C enumerators against brute force (Fractions) on small random instances (one-probe and two-probe).
  up <key>   one-probe U(w): full enumeration of all 2^B vertices + exact edge pass (keys: S1 policies of
             p6h_cert.json, B24_mu1/B36_mu1/B39_mu3_2 of p6h_upper.json).
  s4 <key>   two-probe (K): feasibility (8.1)+(K) exact, full enumeration + exact edge pass.
  s4lp <key> (numerical) own float LP of the two-probe (K) class at small B, to compare with the P6H search value.
  explore    (numerical, exploration only) width profiles at B=12, two-probe class at x=1, B=32 timing.
  finish     final Fraction comparisons (U < 2L etc.) from the stored results.
Results are merged into pc_independent_P6H.json.
"""
import json, os, subprocess, sys, tempfile, time, random, itertools
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "pc_independent_P6H.json")
TMP = os.path.join(tempfile.gettempdir(), "pc6h_build")
os.makedirs(TMP, exist_ok=True)


def save(key, val):
    data = json.load(open(OUT)) if os.path.exists(OUT) else {}
    data[key] = val
    json.dump(data, open(OUT, "w"), indent=1)


def log(s):
    print(time.strftime("%H:%M:%S"), s, flush=True)


# =====================================================================================================================
# C program 1: one-probe cell game.  Pint(T) = q^2 SC P(1_T) = q SC (q-k) + q Q(T) - (q-k) L(T), feasible iff k <= q
# (own derivation from (1.3): P = c + u q(s) - u c sum_b W_b s_b, c = 1 - k/q, u = 1/q).
# pass 1: per-row minima (row = high bits).  pass 2: rows with rowmin <= Vmin + floor(amax/4): every near vertex is
# recomputed from scratch (O(B^2)), all incident edges evaluated; an edge (T0,j) with 0<dm<2a has interior minimum
# P0 - dm^2/(4a); we keep num = 4a(P0-Vmin) - dm^2 (int128 comparisons num1*a2 < num2*a1).
# =====================================================================================================================
C1 = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef int64_t i64; typedef __int128 i128;
#define BIG ((i64)1<<60)
static int B,q,lo,hi; static i64 SC; static i64 W[64][64],Ws[64][64],Wrow[64];
static i64 pint_direct(uint64_t T,int *kk){ i64 Q=0,L=0; int k=0;
  for(int b=0;b<B;b++) if((T>>b)&1){k++; L+=Wrow[b]; for(int c=b+1;c<B;c++) if((T>>c)&1) Q+=W[b][c];}
  *kk=k; return (i64)q*SC*(q-k)+(i64)q*Q-(i64)(q-k)*L; }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); lo=atoi(argv[2]);
  if(fscanf(f,"%d %d %ld",&B,&q,&SC)!=3) return 2;
  for(int i=0;i<B;i++)for(int j=0;j<B;j++){ if(fscanf(f,"%ld",&W[i][j])!=1) return 2; }
  fclose(f);
  for(int i=0;i<B;i++){Wrow[i]=0;for(int j=0;j<B;j++){Ws[i][j]=W[i][j]+W[j][i];Wrow[i]+=W[i][j];}}
  i64 amax=0; for(int i=0;i<B;i++) if(Wrow[i]>amax) amax=Wrow[i];
  hi=B-lo; uint64_t nlo=1ull<<lo, nrow=1ull<<hi;
  int *klo=malloc(nlo*sizeof(int)); i64*Llo=malloc(nlo*8),*Qlo=malloc(nlo*8);
  klo[0]=0;Llo[0]=0;Qlo[0]=0;
  for(int i=0;i<lo;i++){uint64_t h=1ull<<i; for(uint64_t t=0;t<h;t++){ i64 d=0; for(int b=0;b<i;b++) if((t>>b)&1) d+=Ws[i][b];
     klo[h+t]=klo[t]+1; Llo[h+t]=Llo[t]+Wrow[i]; Qlo[h+t]=Qlo[t]+d; }}
  /* XL[khi][t] = -q SC klo + q Qlo + klo Llo - (q-khi) Llo   (BIG if klo+khi>q) */
  i64 **XL=malloc((hi+1)*sizeof(i64*));
  for(int kh=0;kh<=hi;kh++){ XL[kh]=aligned_alloc(64,nlo*8); for(uint64_t t=0;t<nlo;t++){
     if(klo[t]+kh>q) XL[kh][t]=BIG; else XL[kh][t]=-(i64)q*SC*klo[t]+(i64)q*Qlo[t]+(i64)klo[t]*Llo[t]-(i64)(q-kh)*Llo[t]; }}
  i64 *rowmin=malloc(nrow*8);
  double t0=omp_get_wtime();
  #pragma omp parallel
  { i64 *dd=aligned_alloc(64,nlo*8);
    #pragma omp for schedule(dynamic,256)
    for(uint64_t Th=0;Th<nrow;Th++){
      int khi=0; i64 Lhi=0,Qhi=0; i64 v[64]; for(int i=0;i<lo;i++) v[i]=0;
      for(int a=0;a<hi;a++) if((Th>>a)&1){ khi++; Lhi+=Wrow[lo+a]; for(int i=0;i<lo;i++) v[i]+=Ws[i][lo+a];
          for(int c=0;c<a;c++) if((Th>>c)&1) Qhi+=Ws[lo+a][lo+c]; }
      if(khi>q){rowmin[Th]=BIG;continue;}
      dd[0]=0; for(int i=0;i<lo;i++){uint64_t h=1ull<<i; i64 inc=(i64)q*v[i]+Lhi; for(uint64_t t=0;t<h;t++) dd[h+t]=dd[t]+inc;}
      i64 Yc=(i64)q*SC*(q-khi)+(i64)q*Qhi-(i64)(q-khi)*Lhi; const i64*xl=XL[khi]; i64 mn=BIG;
      for(uint64_t t=0;t<nlo;t++){ i64 P=xl[t]+dd[t]; mn = P<mn?P:mn; }
      rowmin[Th]= mn>=BIG/2 ? BIG : mn+Yc;
    }
    free(dd);
  }
  i64 vmin=BIG; for(uint64_t r=0;r<nrow;r++) if(rowmin[r]<vmin) vmin=rowmin[r];
  double t1=omp_get_wtime();
  i64 thr=vmin+amax/4;   /* integer P: 4P <= 4vmin+amax  <=>  P <= vmin + floor(amax/4) */
  i64 nnear=0,nminv=0,nbelow=0,nfeas=0; uint64_t argv_=0; int have=0;
  i128 bnum=0; i64 ba=1; uint64_t bT0=0; int bj=-1; i64 bP0=0,bP1=0;
  #pragma omp parallel
  { i64 *dd=aligned_alloc(64,nlo*8);
    i64 l_near=0,l_min=0,l_below=0; uint64_t l_arg=0; int l_have=0;
    i128 l_num=0; i64 l_a=1; uint64_t l_T0=0; int l_j=-1; i64 l_P0=0,l_P1=0;
    #pragma omp for schedule(dynamic,64)
    for(uint64_t Th=0;Th<nrow;Th++){
      if(rowmin[Th]>thr) continue;
      int khi=0; i64 Lhi=0,Qhi=0; i64 v[64]; for(int i=0;i<lo;i++) v[i]=0;
      for(int a=0;a<hi;a++) if((Th>>a)&1){ khi++; Lhi+=Wrow[lo+a]; for(int i=0;i<lo;i++) v[i]+=Ws[i][lo+a];
          for(int c=0;c<a;c++) if((Th>>c)&1) Qhi+=Ws[lo+a][lo+c]; }
      dd[0]=0; for(int i=0;i<lo;i++){uint64_t h=1ull<<i; i64 inc=(i64)q*v[i]+Lhi; for(uint64_t t=0;t<h;t++) dd[h+t]=dd[t]+inc;}
      i64 Yc=(i64)q*SC*(q-khi)+(i64)q*Qhi-(i64)(q-khi)*Lhi; const i64*xl=XL[khi];
      for(uint64_t t=0;t<nlo;t++){
        if(xl[t]>=BIG/2) continue;
        i64 P=xl[t]+dd[t]+Yc; if(P>thr) continue;
        uint64_t T=(Th<<lo)|t; int k; i64 Pd=pint_direct(T,&k);
        if(Pd!=P||k>q){ fprintf(stderr,"MISMATCH table vs direct\n"); exit(3); }
        l_near++; if(P==vmin){ l_min++; if(!l_have){l_have=1;l_arg=T;} }
        for(int j=0;j<B;j++){ i64 a=Wrow[j]; if(a==0) continue;
          uint64_t T0,T1; i64 P0,P1; int kk;
          if((T>>j)&1){ T0=T^(1ull<<j); T1=T; P1=P; P0=pint_direct(T0,&kk); }
          else { if(k+1>q) continue; T0=T; T1=T|(1ull<<j); P0=P; P1=pint_direct(T1,&kk); }
          i64 dm=a-(P1-P0);
          if(dm>0 && dm<2*a){ i128 num=(i128)4*a*(P0-vmin)-(i128)dm*dm;
            if(num<0){ l_below++; if(num*(i128)l_a < l_num*(i128)a){ l_num=num;l_a=a;l_T0=T0;l_j=j;l_P0=P0;l_P1=P1; } } }
        }
      }
    }
    #pragma omp critical
    { nnear+=l_near; nminv+=l_min; nbelow+=l_below; if(l_have&&(!have||l_arg<argv_)){have=1;argv_=l_arg;}
      if(l_j>=0 && (bj<0 || l_num*(i128)ba < bnum*(i128)l_a || (l_num*(i128)ba==bnum*(i128)l_a && l_T0<bT0))){bnum=l_num;ba=l_a;bT0=l_T0;bj=l_j;bP0=l_P0;bP1=l_P1;} }
    free(dd);
  }
  double t2=omp_get_wtime();
  /* number of feasible vertices is not needed for the verdict */
  printf("{\"B\":%d,\"q\":%d,\"vmin\":%ld,\"amax\":%ld,\"n_near\":%ld,\"n_min\":%ld,\"argmin_vertex\":%lu,\"n_edge_visits_below\":%ld,",B,q,vmin,amax,nnear,nminv,argv_,nbelow);
  /* bnum fits in int64 here (|num| < 9 amax^2 checked by caller) */
  printf("\"edge_j\":%d,\"edge_T0\":%lu,\"edge_num\":%ld,\"edge_a\":%ld,\"edge_P0\":%ld,\"edge_P1\":%ld,\"secs_pass1\":%.1f,\"secs_pass2\":%.1f}\n",bj,bT0,(i64)bnum,ba,bP0,bP1,t1-t0,t2-t1);
  return 0; }
"""

# =====================================================================================================================
# C program 2: two-probe cell game at beta = 1/2 (mu = 1), widths k_b/K.  Own derivation from (8.2):
#   K^2 SC P2(1_T) = SC K (K-kT) + G(s) - (K-kT) H(s),  s = 1_T, with the multi-affine polynomials
#   G(s) = K [ sum_{i<j} k_j W_ij s_i s_j + sum_{a<b<d} k_d Z_abd (1-s_a) s_b s_d ]
#   H(s) =     sum_{i<j} k_j W_ij s_i     + sum_{a<b<d} k_d Z_abd (1-s_a) s_b .
# Expanded into monomials (python, exact ints): G: quadratic Q2 + cubic C3;  H: linear l + quadratic H2.
# Gray-code walk maintaining value, gradient and Hessian of G, value and gradient of H (all exact int64).
# Along an edge (T0, j): theta^2 coefficient a = k_j * dH/ds_j (own derivation; equals Lemma C_K).
# =====================================================================================================================
C2 = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef int64_t i64; typedef __int128 i128;
#define MB 34
static int B,L; static i64 SC,K,abar; static i64 kk[MB],Q2[MB][MB],H1[MB],H2[MB][MB]; static i64 C3[MB][MB][MB];
typedef struct { i64 g,h,kT; i64 gG[MB],gH[MB]; i64 hG[MB][MB]; uint64_t T; } St;
static inline void flip(St*s,int j){
  int on=(s->T>>j)&1; i64 sg= on?-1:1;
  s->g+=sg*s->gG[j]; s->h+=sg*s->gH[j]; s->kT+=sg*kk[j];
  for(int i=0;i<B;i++){ s->gG[i]+=sg*s->hG[i][j]; s->gH[i]+=sg*H2[i][j]; }
  for(int i=0;i<B;i++){ i64*restrict hr=s->hG[i]; const i64*restrict c=C3[j][i]; for(int i2=0;i2<B;i2++) hr[i2]+=sg*c[i2]; }
  s->T^=(1ull<<j);
}
static void init(St*s){ s->g=0;s->h=0;s->kT=0;s->T=0; for(int i=0;i<B;i++){s->gG[i]=0;s->gH[i]=H1[i];for(int j=0;j<B;j++)s->hG[i][j]=Q2[i][j];} }
static inline i64 pval(i64 g,i64 h,i64 kT){ return SC*K*(K-kT)+g-(K-kT)*h; }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); L=atoi(argv[2]);
  if(fscanf(f,"%d %ld %ld %ld",&B,&K,&SC,&abar)!=4) return 2;
  for(int i=0;i<B;i++) if(fscanf(f,"%ld",&kk[i])!=1) return 2;
  for(int i=0;i<B;i++) if(fscanf(f,"%ld",&H1[i])!=1) return 2;
  for(int i=0;i<B;i++)for(int j=0;j<B;j++) if(fscanf(f,"%ld",&Q2[i][j])!=1) return 2;
  for(int i=0;i<B;i++)for(int j=0;j<B;j++) if(fscanf(f,"%ld",&H2[i][j])!=1) return 2;
  for(int i=0;i<B;i++)for(int j=0;j<B;j++)for(int d=0;d<B;d++) if(fscanf(f,"%ld",&C3[i][j][d])!=1) return 2;
  fclose(f);
  if(L>B) L=B; uint64_t nch=1ull<<(B-L), nl=1ull<<L;
  i64*cmin=malloc(nch*8); double t0=omp_get_wtime();
  #pragma omp parallel
  { St s;
    #pragma omp for schedule(dynamic,4)
    for(uint64_t h=0;h<nch;h++){ init(&s); for(int b=0;b<B-L;b++) if((h>>b)&1) flip(&s,L+b);
      i64 mn=pval(s.g,s.h,s.kT);
      for(uint64_t i=1;i<nl;i++){ int j=__builtin_ctzll(i); flip(&s,j); i64 P=pval(s.g,s.h,s.kT); if(P<mn) mn=P; }
      cmin[h]=mn; }
  }
  i64 vmin=cmin[0]; for(uint64_t h=0;h<nch;h++) if(cmin[h]<vmin) vmin=cmin[h];
  double t1=omp_get_wtime();
  i64 thr=vmin+abar/4; i64 nnear=0,nminv=0,nbelow=0; uint64_t argv_=0; int have=0;
  i128 bnum=0; i64 ba=1; uint64_t bT0=0; int bj=-1; i64 bP0=0,bP1=0; i64 amax_seen=0;
  #pragma omp parallel
  { St s; i64 l_near=0,l_min=0,l_below=0,l_amax=0; uint64_t l_arg=0; int l_have=0;
    i128 l_num=0; i64 l_a=1; uint64_t l_T0=0; int l_j=-1; i64 l_P0=0,l_P1=0;
    #pragma omp for schedule(dynamic,4)
    for(uint64_t h=0;h<nch;h++){ if(cmin[h]>thr) continue;
      init(&s); for(int b=0;b<B-L;b++) if((h>>b)&1) flip(&s,L+b);
      for(uint64_t i=0;i<nl;i++){ if(i>0){int j=__builtin_ctzll(i); flip(&s,j);}
        i64 P=pval(s.g,s.h,s.kT); if(P>thr) continue;
        l_near++; if(P==vmin){l_min++; if(!l_have||s.T<l_arg){l_have=1;l_arg=s.T;}}
        for(int j=0;j<B;j++){ int on=(s.T>>j)&1; i64 sg=on?-1:1;
          i64 Po=pval(s.g+sg*s.gG[j], s.h+sg*s.gH[j], s.kT+sg*kk[j]);
          i64 P0= on?Po:P, P1= on?P:Po; uint64_t T0= on? (s.T^(1ull<<j)) : s.T;
          i64 a=kk[j]*s.gH[j]; if(a>l_amax) l_amax=a; if(a<=0) continue;
          i64 dm=a-(P1-P0);
          if(dm>0 && dm<2*a){ i128 num=(i128)4*a*(P0-vmin)-(i128)dm*dm;
            if(num<0){ l_below++; if(l_j<0 || num*(i128)l_a < l_num*(i128)a){ l_num=num;l_a=a;l_T0=T0;l_j=j;l_P0=P0;l_P1=P1; } } }
        }
      } }
    #pragma omp critical
    { nnear+=l_near; nminv+=l_min; nbelow+=l_below; if(l_amax>amax_seen) amax_seen=l_amax; if(l_have&&(!have||l_arg<argv_)){have=1;argv_=l_arg;}
      if(l_j>=0 && (bj<0 || l_num*(i128)ba < bnum*(i128)l_a || (l_num*(i128)ba==bnum*(i128)l_a && l_T0<bT0))){bnum=l_num;ba=l_a;bT0=l_T0;bj=l_j;bP0=l_P0;bP1=l_P1;} }
  }
  double t2=omp_get_wtime();
  printf("{\"B\":%d,\"vmin\":%ld,\"abar\":%ld,\"amax_seen_at_near\":%ld,\"n_near\":%ld,\"n_min\":%ld,\"argmin_vertex\":%lu,\"n_edge_visits_below\":%ld,",B,vmin,abar,amax_seen,nnear,nminv,argv_,nbelow);
  printf("\"edge_j\":%d,\"edge_T0\":%lu,\"edge_a\":%ld,\"edge_P0\":%ld,\"edge_P1\":%ld,\"secs_pass1\":%.1f,\"secs_pass2\":%.1f}\n",bj,bT0,ba,bP0,bP1,t1-t0,t2-t1);
  return 0; }
"""


def build(name, src):
    c = os.path.join(TMP, name + ".c"); exe = os.path.join(TMP, name)
    if not os.path.exists(exe) or open(c).read() != src:
        open(c, "w").write(src)
        subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-o", exe, c])
    return exe


# =====================================================================================================================
# one-probe: exact helpers
# =====================================================================================================================
def P1_def(W, SC, u, s):
    """(1.3) from the definition, Fractions."""
    B = len(W); c = 1 - u * sum(s); tot = Fr(0)
    for b in range(B):
        if s[b]:
            for b2 in range(b + 1, B):
                if W[b][b2]:
                    tot += Fr(W[b][b2], SC) * s[b] * (s[b2] - c)
    return c + u * tot


def unpack_upper(up, B):
    assert len(up) == B * (B - 1) // 2 and all(isinstance(v, int) and v >= 0 for v in up)
    W = [[0] * B for _ in range(B)]; it = iter(up)
    for b in range(B):
        for b2 in range(b + 1, B):
            W[b][b2] = next(it)
    return W


def one_probe_feasible(W, SC, u):
    f = [max(Fr(max(row), SC), u * Fr(sum(row), SC)) for row in W]
    return sum(f), all(0 <= x <= 1 for x in f)


def run_one_probe(W, SC, q, lo=None):
    """returns exact min_D P (Fraction), details.  Requires u = 1/q, q integer."""
    B = len(W); u = Fr(1, q)
    sw = sum(map(sum, W)); amax = max(sum(r) for r in W)
    PB = q * SC * max(q, B) + q * sw + max(q, B) * sw          # |Pint| <= PB
    assert 4 * PB < 2 ** 59 and 9 * amax * amax < 2 ** 62 and 4 * amax * (PB + PB) < 2 ** 126
    lo = lo or min(14, B // 2)
    exe = build("c1", C1)
    fn = os.path.join(TMP, "w_%d_%d.txt" % (os.getpid(), B))
    with open(fn, "w") as f:
        f.write("%d %d %d\n" % (B, q, SC))
        for r in W:
            f.write(" ".join(map(str, r)) + "\n")
    out = subprocess.check_output([exe, fn, str(lo)]).decode()
    os.remove(fn)
    r = json.loads(out)
    scale = q * q * SC
    # re-evaluate the vertex argmin from the definition
    T = r["argmin_vertex"]
    sv = [Fr((T >> b) & 1) for b in range(B)]
    assert u * sum(sv) <= 1
    Pv = P1_def(W, SC, u, sv)
    assert Pv * scale == r["vmin"], "vertex witness"
    best = Pv; arg = {"type": "vertex", "T_cells_1based": [b + 1 for b in range(B) if (T >> b) & 1]}
    if r["edge_j"] >= 0:
        j = r["edge_j"]; T0 = r["edge_T0"]; a = r["edge_a"]; P0 = r["edge_P0"]; P1 = r["edge_P1"]
        assert a == sum(W[j]) and not (T0 >> j) & 1
        s = [Fr((T0 >> b) & 1) for b in range(B)]
        assert P1_def(W, SC, u, s) * scale == P0
        s[j] = Fr(1); assert u * sum(s) <= 1 and P1_def(W, SC, u, s) * scale == P1
        dm = a - (P1 - P0); assert 0 < dm < 2 * a
        th = Fr(dm, 2 * a); s[j] = th
        Pe = P1_def(W, SC, u, s)
        assert Pe * scale == Fr(P0) - Fr(dm * dm, 4 * a) and u * sum(s) <= 1
        assert Pe < Pv
        best = Pe; arg = {"type": "edge", "T0_cells_1based": [b + 1 for b in range(B) if (T0 >> b) & 1],
                          "j_1based": j + 1, "theta": str(th)}
    r["argmin"] = arg; r["Pmin_exact"] = str(best)
    return best, Pv, r


def brute_one_probe(W, SC, q):
    """Corollary C1 by brute force with Fractions (all vertices of D, all edges incl. theta_max)."""
    B = len(W); u = Fr(1, q); best = None
    vals = {}
    for T in range(1 << B):
        s = [Fr((T >> b) & 1) for b in range(B)]
        vals[T] = P1_def(W, SC, u, s)
    for T in range(1 << B):
        k = bin(T).count("1")
        if k > q:
            continue
        if best is None or vals[T] < best:
            best = vals[T]
        for j in range(B):
            if (T >> j) & 1 or k + 1 > q:
                continue
            a = Fr(sum(W[j]), SC) * u * u
            p0, p1 = vals[T], vals[T | (1 << j)]
            if a > 0:
                th = (a + p0 - p1) / (2 * a)
                if 0 < th < 1:
                    v = p0 + (p1 - p0 - a) * th + a * th * th
                    if v < best:
                        best = v
    return best


# =====================================================================================================================
# two-probe: exact helpers
# =====================================================================================================================
def P2_def(s, B, K, SC, k, W, Z):
    """(8.2) with mu = 1, from the definition, Fractions.  Z: dict (a,b,d)->int."""
    nu = [Fr(v, K) for v in k]
    c = 1 - sum(nu[b] * s[b] for b in range(B))
    P = c
    for i in range(B):
        if s[i]:
            for j in range(i + 1, B):
                if W[i][j]:
                    P += nu[j] * Fr(W[i][j], SC) * s[i] * (s[j] - c)
    for (a, b, d), z in Z.items():
        P += nu[d] * Fr(z, SC) * (1 - s[a]) * s[b] * (s[d] - c)
    return P


def two_probe_feasible(B, K, SC, k, W, Z, Y, F):
    """(8.1) and (K) in integers (scaled by SC, widths k/K, mu = 1).  Returns list of violated items."""
    bad = []
    if not (all(v > 0 for v in k) and sum(k) == K): bad.append("widths")
    if any(v < 0 for r in W for v in r) or any(v < 0 for v in Z.values()) or any(v < 0 for r in Y for v in r) or any(v < 0 for v in F):
        bad.append("sign")
    for i in range(B):
        for j in range(B):
            if j <= i and (W[i][j] or Y[i][j]): bad.append(("support", i, j))
    for (a, b, d) in Z:
        if not (0 <= a < b < d < B): bad.append(("zsupport", a, b, d))
    if sum(F) > SC: bad.append("sumF")
    zrow = {}
    zcol = {}      # (a, d) -> sum over b of Z[a,b,d]  (a < b < d)
    for (a, b, d), z in Z.items():
        zrow.setdefault((a, b), []).append((d, z))
        zcol[(a, d)] = zcol.get((a, d), 0) + z
    for a in range(B):
        if max(W[a]) > F[a]: bad.append(("w<=f", a))
        if sum(k[j] * W[a][j] for j in range(B)) > K * F[a]: bad.append(("sum nu w<=f", a))
        if sum(Y[a]) > F[a]: bad.append(("sum y<=f", a))
        for b in range(a + 1, B):
            zs = zrow.get((a, b), [])
            if zs and max(z for _, z in zs) > Y[a][b]: bad.append(("z<=y", a, b))
            sz = sum(k[d] * z for d, z in zs)
            if sz > K * Y[a][b]: bad.append(("sum nu z<=y", a, b))
            # (K): nu_b w_ab >= sum_{d>b} nu_d z_abd + nu_b sum_{a<m<b} z_amb
            if k[b] * W[a][b] < sz + k[b] * zcol.get((a, b), 0): bad.append(("(K)", a, b))
    return bad


def two_probe_poly(B, K, SC, k, W, Z):
    """monomial coefficients (exact ints) of G and H."""
    Q2 = [[0] * B for _ in range(B)]; H1 = [0] * B; H2 = [[0] * B for _ in range(B)]
    C3 = [[[0] * B for _ in range(B)] for _ in range(B)]
    for i in range(B):
        for j in range(i + 1, B):
            if W[i][j]:
                t = k[j] * W[i][j]
                Q2[i][j] += K * t; Q2[j][i] += K * t; H1[i] += t
    for (a, b, d), z in Z.items():
        t = k[d] * z
        # G: K t (1-s_a) s_b s_d = K t s_b s_d - K t s_a s_b s_d
        Q2[b][d] += K * t; Q2[d][b] += K * t
        for p in itertools.permutations((a, b, d)):
            C3[p[0]][p[1]][p[2]] -= K * t
        # H: t (1-s_a) s_b = t s_b - t s_a s_b
        H1[b] += t; H2[a][b] -= t; H2[b][a] -= t
    return Q2, H1, H2, C3


def run_two_probe(B, K, SC, k, W, Z, L=20):
    Q2, H1, H2, C3 = two_probe_poly(B, K, SC, k, W, Z)
    # abar = max_j k_j [ sum_d k_d W_jd + sum_{a<j<d} k_d Z_ajd ]  (upper bound of the theta^2 coefficient)
    ab = [sum(k[d] * W[j][d] for d in range(B)) for j in range(B)]
    for (a, b, d), z in Z.items():
        ab[b] += k[d] * z
    abar = max(k[j] * ab[j] for j in range(B))
    # int64 bounds (Python ints): |G|, |H| and every maintained quantity bounded by sums of absolute coefficients
    Gabs = sum(abs(v) for r in Q2 for v in r) // 2 + sum(abs(v) for a in C3 for r in a for v in r) // 6
    Habs = sum(abs(v) for v in H1) + sum(abs(v) for r in H2 for v in r) // 2
    PB = SC * K * K + Gabs + K * Habs
    grad = 2 * Gabs + 2 * K * Habs       # crude bound for gradients/Hessian entries too
    assert PB + grad < 2 ** 61, PB
    assert 4 * abar * (2 * PB) + (2 * abar + 2 * PB) ** 2 < 2 ** 125 and 4 * abar * 4 * abar * 2 * PB < 2 ** 126
    exe = build("c2", C2)
    fn = os.path.join(TMP, "z_%d_%d.txt" % (os.getpid(), B))
    with open(fn, "w") as f:
        f.write("%d %d %d %d\n" % (B, K, SC, abar))
        f.write(" ".join(map(str, k)) + "\n"); f.write(" ".join(map(str, H1)) + "\n")
        for r in Q2: f.write(" ".join(map(str, r)) + "\n")
        for r in H2: f.write(" ".join(map(str, r)) + "\n")
        for a in C3:
            for r in a: f.write(" ".join(map(str, r)) + "\n")
    out = subprocess.check_output([exe, fn, str(L)]).decode()
    os.remove(fn)
    r = json.loads(out)
    scale = K * K * SC
    T = r["argmin_vertex"]
    Pv = P2_def([Fr((T >> b) & 1) for b in range(B)], B, K, SC, k, W, Z)
    assert Pv * scale == r["vmin"], "vertex witness"
    best = Pv; arg = {"type": "vertex", "T_cells_1based": [b + 1 for b in range(B) if (T >> b) & 1]}
    if r["edge_j"] >= 0:
        j = r["edge_j"]; T0 = r["edge_T0"]; a = r["edge_a"]; P0 = r["edge_P0"]; P1 = r["edge_P1"]
        s = [Fr((T0 >> b) & 1) for b in range(B)]; assert s[j] == 0
        assert P2_def(s, B, K, SC, k, W, Z) * scale == P0
        s[j] = Fr(1); assert P2_def(s, B, K, SC, k, W, Z) * scale == P1
        s[j] = Fr(1, 2)   # a from the definition: phi(1/2) = (P0+P1)/2 - a/4
        assert (Fr(P0 + P1, 2) - P2_def(s, B, K, SC, k, W, Z) * scale) * 4 == a, "theta^2 coefficient"
        dm = a - (P1 - P0); assert 0 < dm < 2 * a
        th = Fr(dm, 2 * a); s[j] = th
        Pe = P2_def(s, B, K, SC, k, W, Z)
        assert Pe * scale == Fr(P0) - Fr(dm * dm, 4 * a)
        if Pe < Pv:
            best = Pe; arg = {"type": "edge", "T0_cells_1based": [b + 1 for b in range(B) if (T0 >> b) & 1],
                              "j_1based": j + 1, "theta": str(th)}
    r["argmin"] = arg; r["Pmin_exact"] = str(best)
    return best, Pv, r


def brute_two_probe(B, K, SC, k, W, Z):
    """vertices + all edges (interior minima) with Fractions from the definition."""
    vals = {}
    for T in range(1 << B):
        vals[T] = P2_def([Fr((T >> b) & 1) for b in range(B)], B, K, SC, k, W, Z)
    best = min(vals.values())
    for T in range(1 << B):
        for j in range(B):
            if (T >> j) & 1:
                continue
            s = [Fr((T >> b) & 1) for b in range(B)]; s[j] = Fr(1, 2)
            p0, p1 = vals[T], vals[T | (1 << j)]
            a = 4 * ((p0 + p1) / 2 - P2_def(s, B, K, SC, k, W, Z))
            if a > 0:
                th = (a + p0 - p1) / (2 * a)
                if 0 < th < 1:
                    v = p0 + (p1 - p0 - a) * th + a * th * th
                    if v < best:
                        best = v
    return best


def random_two_probe(rng, B, SC, K_target):
    """random integer policy satisfying (8.1)+(K) (for self-tests)."""
    k = [rng.randint(1, 4) for _ in range(B)]; K = sum(k)
    while True:
        Z = {}
        for a in range(B):
            for b in range(a + 1, B):
                for d in range(b + 1, B):
                    if rng.random() < 0.5:
                        Z[(a, b, d)] = rng.randint(0, SC // (6 * B))
        W = [[0] * B for _ in range(B)]; Y = [[0] * B for _ in range(B)]
        for a in range(B):
            for b in range(a + 1, B):
                zs = [(d, Z[(a, b, d)]) for d in range(b + 1, B) if (a, b, d) in Z]
                sz = sum(k[d] * z for d, z in zs)
                Y[a][b] = max([z for _, z in zs] + [-(-sz // K)] + [0])
                need = sz + k[b] * sum(Z.get((a, m, b), 0) for m in range(a + 1, b))
                W[a][b] = -(-need // k[b]) + rng.randint(0, SC // (4 * B))
        F = [max(max(W[a]), -(-sum(k[j] * W[a][j] for j in range(B)) // K), sum(Y[a])) for a in range(B)]
        if sum(F) <= SC:
            return k, K, W, Z, Y, F
        # shrink
        SCs = sum(F)
        return k, K, W, Z, Y, F, SCs


# =====================================================================================================================
# sections
# =====================================================================================================================
def sec_selftest():
    rng = random.Random(20261209); res = {"one_probe": [], "two_probe": []}
    for trial in range(14):
        B = rng.choice([6, 7, 8, 9, 10]); q = rng.choice([B, B, max(2, B - rng.randint(1, 4))]); SC = 1000
        W = [[(rng.randint(0, 300) if b2 > b and rng.random() < 0.8 else 0) for b2 in range(B)] for b in range(B)]
        bf = brute_one_probe(W, SC, q)
        mine, _, r = run_one_probe(W, SC, q, lo=rng.choice([2, 3, B // 2]))
        res["one_probe"].append({"B": B, "q": q, "equal": bf == mine, "argmin": r["argmin"]["type"]})
        assert bf == mine, (B, q, bf, mine)
    for trial in range(10):
        B = rng.choice([5, 6, 7, 8]); SC = 100000
        out = random_two_probe(rng, B, SC, 0)
        k, K, W, Z, Y, F = out[:6]
        SC2 = out[6] if len(out) > 6 else SC          # enlarge the scale so that sum F <= SC
        bad = two_probe_feasible(B, K, SC2, k, W, Z, Y, F)
        assert not bad, bad
        bf = brute_two_probe(B, K, SC2, k, W, Z)
        mine, _, r = run_two_probe(B, K, SC2, k, W, Z, L=rng.choice([2, 3, B]))
        res["two_probe"].append({"B": B, "K": K, "equal": bf == mine, "argmin": r["argmin"]["type"]})
        assert bf == mine, (B, bf, mine)
    # two-probe WITHOUT (K) and with negative a's: the enumerator must still equal brute force over vertices+edges
    for trial in range(6):
        B = 6; SC = 1000; k = [rng.randint(1, 3) for _ in range(B)]; K = sum(k)
        W = [[(rng.randint(0, 50) if j > i else 0) for j in range(B)] for i in range(B)]
        Z = {(a, b, d): rng.randint(0, 200) for a in range(B) for b in range(a + 1, B) for d in range(b + 1, B)}
        bf = brute_two_probe(B, K, SC, k, W, Z)
        mine, _, r = run_two_probe(B, K, SC, k, W, Z, L=3)
        # without (K) the pruning bound abar still holds (a <= abar), so vertices+edges must agree
        res["two_probe"].append({"B": B, "K": K, "noK": True, "equal": bf == mine})
        assert bf == mine
    # Lemma B numerical sanity: random interior points never below the certified minimum (one-probe)
    B = 8; q = 6; SC = 1000
    W = [[(rng.randint(0, 300) if b2 > b else 0) for b2 in range(B)] for b in range(B)]
    mn = brute_one_probe(W, SC, q); worst = None
    for _ in range(20000):
        s = [Fr(rng.randint(0, 20), 20) for _ in range(B)]
        if Fr(1, q) * sum(s) > 1:
            continue
        v = P1_def(W, SC, Fr(1, q), s)
        worst = v if worst is None or v < worst else worst
    res["lemmaB_random_points_min_minus_certified_min"] = float(worst - mn)
    assert worst >= mn
    res["PASS"] = True
    save("selftest", res); log("selftest PASS: %d one-probe, %d two-probe instances" % (len(res["one_probe"]), len(res["two_probe"])))


def lower_eval(r):
    beta = Fr(r["beta"]); x = Fr(r["x"]); G = r["G"]; D = r["denominator_D"]; mu = (1 - beta) / beta
    sA = Fr(0); sC = Fr(0); Lam = Fr(0); Xi = [Fr(0)] * G; seen = set()
    for i, j, l in r["support"]:
        assert isinstance(i, int) and isinstance(j, int) and isinstance(l, int)
        assert l > 0 and i >= 0 and j >= 1 and i + j <= G and Fr(j, G) <= 1 / mu, (i, j, l)
        assert (i, j) not in seen; seen.add((i, j))
        lam = Fr(l, D); dl = Fr(i, G); et = Fr(j, G)
        Aw = (1 / mu) * (1 / (1 - beta) - dl - et); Cw = beta * (et - dl / mu)
        assert Aw > 0
        sA += lam * Aw; sC += lam * Cw; Lam += lam
        for kk in range(i, i + j):
            Xi[kk] += lam * (1 - dl) * Fr(i + j - kk, G)
    XiS = max(Xi); kS = Xi.index(XiS)
    LG = (sC - x * XiS) / sA

    def num(n): return sC - x * XiS - (Lam / n) * (beta + x * (2 + Fr(1, n)))
    def Ln(n): return num(n) / (sA + Lam / (mu * n))
    return dict(beta=beta, x=x, G=G, mu=mu, sA=sA, sC=sC, Lam=Lam, XiS=XiS, kS=kS, LG=LG, Ln=Ln, num=num)


def least_m(pred, lo, hi, step=1):
    """least m in lo, lo+step, ... with pred true (pred monotone)."""
    assert pred(hi) and not pred(lo)
    a, b = lo, hi
    while b - a > step:
        mid = a + ((b - a) // (2 * step)) * step
        if mid == a: mid = a + step
        if pred(mid): b = mid
        else: a = mid
    return b


def sec_lower():
    data = json.load(open(os.path.join(HERE, "p6h_lower.json")))
    big = json.load(open(os.path.join(HERE, "p6h_big_cert.json")))
    res = {}
    for key, ukey, B in (("beta=1/2,x=1,G=1200", "S2_beta1_2_B36", 36), ("beta=2/5,x=1,G=1200", "S3_beta2_5_B39", 39)):
        r = data[key]; e = lower_eval(r)
        beta, mu, G = e["beta"], e["mu"], e["G"]
        out = {"n_support": len(r["support"]), "L_G_exact": str(e["LG"]), "L_G": float(e["LG"]),
               "equals_stored_L_G": str(e["LG"]) == r["L_G_exact"],
               "equals_stored_sums": [str(e["sA"]) == r["sum_lam_A"], str(e["sC"]) == r["sum_lam_C"],
                                      str(e["Lam"]) == r["Lambda"], str(e["XiS"]) == r["max_Xi"], e["kS"] == r["argmax_k"]],
               "numerator_at_n=G_positive": bool(e["num"](G) > 0),
               "L(n=G)": float(e["Ln"](G)), "L(n=G)_exact": str(e["Ln"](G))}
        # monotone: numerator increasing & positive at n = G, denominator decreasing & positive  => L(n) increasing
        chk = [e["Ln"](n) for n in (G, G + 1, 2 * G, 10 * G, 10 ** 6, 10 ** 9)]
        out["L_increasing_on_samples"] = all(chk[i] < chk[i + 1] for i in range(len(chk) - 1)) and chk[-1] < e["LG"]
        # thresholds of Theorem 3(c)/4(c) with the claimed U (the U itself is recomputed in section 'up')
        U = Fr(big[ukey]["U_exact"]); out["U_claimed"] = str(U)
        out["U_lt_2L_with_claimed_U"] = bool(U < 2 * e["LG"]); out["ratio_with_claimed_U"] = float(U / e["LG"])
        out["margin_2L_minus_U"] = float(2 * e["LG"] - U)
        eps_gen = 10 * B + 3
        if beta == Fr(1, 2):
            n_of = lambda m: m; step = 1; mlo = 1200
            sub = 36                                    # 36 | n = m
        else:
            n_of = lambda m: 3 * m // 2; step = 2; mlo = 800     # m even, n = 3m/2
            sub = 26                                    # 39 | 3m/2  <=>  26 | m
        pg = lambda m: U + Fr(eps_gen, m) < 2 * e["Ln"](n_of(m))
        ps = lambda m: U + Fr(2, m) < 2 * e["Ln"](n_of(m))
        hi = 10 ** 10 if beta == Fr(1, 2) else 10 ** 10
        mg = least_m(pg, mlo, hi - hi % step, step)
        out["least_m_general"] = mg
        lo_s = mlo + (-mlo) % sub
        ms = least_m(ps, lo_s, 10 ** 9 - 10 ** 9 % sub + sub, sub)
        out["least_m_divisible"] = ms; out["divisibility"] = "%d | m" % sub
        # float LP optimum check is not needed for validity; record the LP value stored
        out["LP_value_float_stored"] = r["LP_value_float"]
        res[key] = out
        log("%s: L_G=%s=%.10f stored-equal=%s  L(G)=%.6f  ratio(claimed U)=%.6f  least m: general %d, divisible(%s) %d"
            % (key, e["LG"], float(e["LG"]), out["equals_stored_L_G"], out["L(n=G)"], out["ratio_with_claimed_U"], mg, out["divisibility"], ms))
    save("lower", res)


def sec_gridlp():
    """Numerical sanity (float LP): the grid relaxation of Lemma W with G = n (no rounding terms) must not exceed the
    exact optimal gap of the paper's Table tab_exact (beta = 1/2, n = m).  Values typed from tab_exact.tex by hand
    in main() via argv to avoid parsing TeX: usage  gridlp n x gopt  [n x gopt ...]"""
    import numpy as np
    from scipy.optimize import linprog
    args = sys.argv[2:]; res = []
    for t in range(0, len(args), 3):
        n = int(args[t]); x = float(args[t + 1]); gopt = float(args[t + 2]); beta = 0.5; mu = 1.0; G = n
        rows = []; rhs = []
        for i in range(G):
            for j in range(1, G - i + 1):
                if j / G > 1 / mu + 1e-12: continue
                A = (1 / mu) * (1 / (1 - beta) - (i + j) / G); C = beta * (j / G - i / (G * mu))
                row = np.zeros(G + 1)
                for k in range(i, i + j):
                    row[k] = -(1 - i / G) * (i + j - k) / G
                row[G] = -A; rows.append(row); rhs.append(-C)
        rows.append(np.r_[np.ones(G), 0]); rhs.append(x)
        obj = np.zeros(G + 1); obj[G] = 1
        r = linprog(obj, A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(0, None)] * (G + 1), method="highs")
        res.append({"n": n, "x": x, "grid_LP_value": r.fun, "paper_exact_gap": gopt, "LP_le_exact": bool(r.fun <= gopt + 1e-9)})
        log("gridlp n=%d x=%g: LP relaxation %.6f  <=  exact optimal gap %.6f : %s" % (n, x, r.fun, gopt, r.fun <= gopt + 1e-9))
    save("gridlp_sanity", res)


def load_one_probe(key):
    for fn, sub in (("p6h_upper.json", None), ("p6h_cert.json", "policies")):
        d = json.load(open(os.path.join(HERE, fn)))
        d = d[sub] if sub else d
        if key in d:
            e = d[key]; return e, fn
    raise KeyError(key)


def sec_up(key):
    e, fn = load_one_probe(key)
    B = e["B"]; SC = e["scale"]; mu = Fr(e["mu"]); beta = 1 / (1 + mu); u = mu / B
    assert u.numerator == 1; q = u.denominator
    W = unpack_upper(e["W_int_upper_rowmajor"], B)
    F, ok = one_probe_feasible(W, SC, u)
    t0 = time.time()
    Pmin, Pv, r = run_one_probe(W, SC, q)
    U = beta - Pmin; V = beta - Pv
    r.update({"source": fn, "beta": str(beta), "u": str(u), "sum_f": str(F), "feasible": bool(ok and F <= 1),
              "U_exact": str(U), "U": float(U), "V_exact": str(V), "V": float(V), "secs_total": round(time.time() - t0, 1),
              "enumeration": "FULL: all 2^%d vertices, exact edge pass over all edges incident to near vertices" % B})
    save("up:" + key, r)
    log("up %s: feasible=%s sum_f=%s  U=%s=%.10f  V=%.10f  vmin=%d near=%d argmin=%s  (%.0fs)" % (
        key, r["feasible"], F, U, float(U), float(V), r["vmin"], r["n_near"], r["argmin"]["type"], time.time() - t0))


def sec_s4(key):
    rr = json.load(open(os.path.join(HERE, "p6h_s4_upper.json")))[key]
    B, K, SC, k = rr["B"], rr["K"], rr["SC"], [int(v) for v in rr["k"]]
    W = [[int(v) for v in row] for row in rr["W"]]; Y = [[int(v) for v in row] for row in rr["Y"]]; F = [int(v) for v in rr["F"]]
    Z = {tuple(int(t) for t in s.split(",")): int(v) for s, v in rr["Z"].items() if int(v) != 0}
    bad = two_probe_feasible(B, K, SC, k, W, Z, Y, F)
    t0 = time.time()
    Pmin, Pv, r = run_two_probe(B, K, SC, k, W, Z, L=min(B, 20))
    U = Fr(1, 2) - Pmin; V = Fr(1, 2) - Pv
    r.update({"K": K, "SC": SC, "feasible_(8.1)+(K)": not bad, "violations": [str(b) for b in bad[:10]],
              "sum_F_over_SC": str(Fr(sum(F), SC)), "sum_Y_over_SC": str(Fr(sum(map(sum, Y)), SC)),
              "U2_exact": str(U), "U2": float(U), "V2": float(V), "U2_lt_1/54": bool(U < Fr(1, 54)),
              "U2_minus_1/54": float(U - Fr(1, 54)), "secs_total": round(time.time() - t0, 1),
              "enumeration": "FULL: all 2^%d vertices, exact edge pass over all edges incident to near vertices" % B})
    save("s4:" + key, r)
    log("s4 %s: feasible=%s  U2=%s=%.10f  V2=%.10f  <1/54: %s  vmin=%d near=%d argmin=%s (%.0fs)" % (
        key, not bad, U, float(U), float(V), r["U2_lt_1/54"], r["vmin"], r["n_near"], r["argmin"]["type"], time.time() - t0))


def sec_s4lp(key, rounds=400, rec=None, quiet=False, mode="x2"):
    """Independent re-derivation of the two-probe (K) class optimum at small B (float LP, own model of (8.1)+(K),
    cutting planes; oracle = all vertices in float + own exact enumerator on the rounded integer policy).
    Purpose: check that the class searched in P6H is the class defined in the theory (no bug hiding a better policy).
    NUMERICAL (float LP) except the exact U2 of the rounded policy."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix, vstack, csr_matrix
    rr = rec or json.load(open(os.path.join(HERE, "p6h_s4_upper.json")))[key]
    B, K, k = rr["B"], rr["K"], [int(v) for v in rr["k"]]; SC = 10 ** 7
    nu = np.array(k, float) / K
    prs = [(i, j) for i in range(B) for j in range(i + 1, B)]; pid = {p: t for t, p in enumerate(prs)}
    trs = [(a, b, d) for a in range(B) for b in range(a + 1, B) for d in range(b + 1, B)]
    nP, nT = len(prs), len(trs); of, ow, oy, oz = 0, B, B + nP, B + 2 * nP; nv = B + 2 * nP + nT + 1
    rows = []; rhs = []
    def row(ent, r=0.0):
        rows.append(ent); rhs.append(r)
    for (i, j) in prs:
        row({ow + pid[(i, j)]: 1, of + i: -1})
    for i in range(B):
        row({**{ow + pid[(i, j)]: nu[j] for j in range(i + 1, B)}, of + i: -1})
        row({**{oy + pid[(i, j)]: 1 for j in range(i + 1, B)}, of + i: -1})
    tid = {t: n for n, t in enumerate(trs)}
    for (a, b) in prs:
        for d in range(b + 1, B):
            row({oz + tid[(a, b, d)]: 1, oy + pid[(a, b)]: -1})
        e = {oz + tid[(a, b, d)]: nu[d] for d in range(b + 1, B)}
        if e:
            row({**e, oy + pid[(a, b)]: -1})
        eK = dict(e)
        for m in range(a + 1, b):
            eK[oz + tid[(a, m, b)]] = nu[b]
        eK[ow + pid[(a, b)]] = -nu[b]
        row(eK)
    # mode "x2": sum f <= 1 (S4, two spare activations).  Exploration only (not part of P6H):
    # mode "x1": sum f + sum y <= 1 (two-probe class at ONE spare activation: E a(empty) = F + Y <= 1);
    # mode "x1_one": sum f <= 1 and y = 0 (the one-probe cell class in the same code, as baseline).
    if mode == "x2":
        row({of + i: 1 for i in range(B)}, 1.0)
    elif mode == "x1":
        row({**{of + i: 1 for i in range(B)}, **{oy + t_: 1 for t_ in range(nP)}}, 1.0)
    else:
        row({of + i: 1 for i in range(B)}, 1.0); row({oy + t_: 1 for t_ in range(nP)}, 0.0)
    A0 = lil_matrix((len(rows), nv))
    for r_, ent in enumerate(rows):
        for c_, v in ent.items():
            A0[r_, c_] = v
    A0 = A0.tocsr(); b0 = np.array(rhs)
    # vertex coefficient matrices
    nV = 1 << B
    S = ((np.arange(nV)[:, None] >> np.arange(B)) & 1).astype(float)
    def coefs(Sx):
        c = 1 - Sx @ nu
        Cw = np.empty((len(Sx), nP)); Cz = np.empty((len(Sx), nT))
        for t, (i, j) in enumerate(prs):
            Cw[:, t] = nu[j] * Sx[:, i] * (Sx[:, j] - c)
        for t, (a, b, d) in enumerate(trs):
            Cz[:, t] = nu[d] * (1 - Sx[:, a]) * Sx[:, b] * (Sx[:, d] - c)
        return c, Cw, Cz
    cV, CwV, CzV = coefs(S)
    rng = np.random.default_rng(1)
    cut_idx = list({0, nV - 1} | set(int(v) for v in rng.integers(0, nV, 200)))
    extra = []      # fractional (edge) points
    hist = []
    for it in range(rounds):
        Sx = np.vstack([S[cut_idx]] + ([np.array(extra)] if extra else []))
        c, Cw, Cz = coefs(Sx)
        R = np.zeros((len(Sx), nv)); R[:, ow:ow + nP] = -Cw; R[:, oz:oz + nT] = -Cz; R[:, -1] = 1
        res = linprog(-np.eye(nv)[-1], A_ub=vstack([A0, csr_matrix(R)]).tocsr(), b_ub=np.r_[b0, c],
                      bounds=[(0, None)] * (nv - 1) + [(None, None)], method="highs")
        x = res.x; t = x[-1]
        Pv = cV + CwV @ x[ow:ow + nP] + CzV @ x[oz:oz + nT]
        order = np.argsort(Pv)[:40]; seen = set(cut_idx)
        newv = [int(v) for v in order if Pv[v] < t - 1e-9 and int(v) not in seen]
        # round to an integer (K)-feasible policy and evaluate exactly
        eps = 1e-6
        while True:
            xs = np.maximum(x[:-1], 0) * (1 - eps)
            Z = {tr: int(xs[oz + n] * SC) for n, tr in enumerate(trs)}
            Z = {tr: v for tr, v in Z.items() if v > 0}
            W = [[0] * B for _ in range(B)]; Y = [[0] * B for _ in range(B)]
            for (a, b) in prs:
                zs = [(d, Z[(a, b, d)]) for d in range(b + 1, B) if (a, b, d) in Z]
                sz = sum(k[d] * z for d, z in zs)
                Y[a][b] = max([int(xs[oy + pid[(a, b)]] * SC), -(-sz // K)] + [z for _, z in zs])
                need = sz + k[b] * sum(Z.get((a, m, b), 0) for m in range(a + 1, b))
                W[a][b] = max(int(xs[ow + pid[(a, b)]] * SC), -(-need // k[b]))
            F = [max(int(xs[of + a] * SC), max(W[a]), -(-sum(k[j] * W[a][j] for j in range(B)) // K), sum(Y[a])) for a in range(B)]
            if sum(F) <= SC: break
            eps *= 2
        assert not two_probe_feasible(B, K, SC, k, W, Z, Y, F)
        Pmin, Pvx, r = run_two_probe(B, K, SC, k, W, Z, L=min(B, 20))
        U = Fr(1, 2) - Pmin
        newe = 0
        if r["argmin"]["type"] == "edge":
            T0 = r["edge_T0"]; j = r["edge_j"]; th = float(Fr(r["argmin"]["theta"]))
            s = [float((T0 >> b) & 1) for b in range(B)]; s[j] = th
            if not any(np.allclose(s, e_, atol=1e-7) for e_ in extra):
                extra.append(s); newe = 1
        hist.append((it, 0.5 - t, float(U)))
        if (it % 20 == 0 or (not newv and not newe)) and not quiet:
            log("s4lp %s it=%d cuts=%d LP gap %.7f  rounded-policy exact U2 %.7f" % (key, it, len(Sx), 0.5 - t, float(U)))
        if not newv and not newe:
            break
        cut_idx += newv
    out = {"B": B, "K": K, "LP_gap_mine_float": 0.5 - t, "rounded_policy_U2_exact": str(U), "rounded_policy_U2": float(U),
           "P6H_LP_gap": rr.get("LP_gap"), "P6H_U_float": rr.get("U_float"), "rounds": it + 1, "k": k,
           "note": "float LP; own model of (8.1)+(K); agreement means the searched class = the class of the theory"}
    if rec is not None:
        return out
    save("s4lp:" + key, out); log(str(out))


def _explore_job(a):
    import numpy as np
    B, name, mode = a
    b = np.arange(1, B + 1)
    if name.startswith("pow"): v = b ** float(name[3:])
    elif name.startswith("geo"): v = float(name[3:]) ** b
    elif name.startswith("shift"):
        b0, g = map(float, name[5:].split("_")); v = (b + b0) ** g
    elif name.startswith("first"):
        v = b ** 0.5; v[0] *= float(name[5:])
    elif name.startswith("last"):
        v = b ** 0.5; v[-1] *= float(name[4:])
    k = np.maximum(1, np.round(v / v.sum() * 20 * B)).astype(int).tolist()
    out = sec_s4lp(name, rec={"B": B, "K": sum(k), "k": k}, quiet=True, mode=mode, rounds=600)
    return {"B": B, "profile": name, "mode": mode, "k": k, "LP_gap_float": float(out["LP_gap_mine_float"]),
            "rounded_policy_U2_exact_value": out["rounded_policy_U2"]}


def sec_explore():
    """EXPLORATION ONLY (float LP + exact value of the rounded policy); not part of any verdict.
    (1) width profiles of the two-probe (K) class at B = 12, x = 2;  (2) two-probe (K) class at x = 1 against the
    one-probe class;  (3) timing of the two-probe enumerator at B = 32 (B = 30 policy padded with two empty cells)."""
    from multiprocessing import Pool
    os.environ["OMP_NUM_THREADS"] = "1"
    jobs = [(12, n, "x2") for n in ("pow0.3", "pow0.4", "pow0.5", "pow0.6", "pow0.7", "pow1.0", "geo1.1", "geo1.2", "shift3_1",
                                    "shift6_1.5", "shift1_0.6", "first0.5", "first0.8", "first1.25", "first2", "last0.5",
                                    "last0.8", "last1.25", "last2")]
    jobs += [(B, g, m) for B in (8, 12, 14) for g in ("pow0.0",) for m in ("x1_one", "x1")] + [(12, "pow0.5", "x1_one"), (12, "pow0.5", "x1")]
    with Pool(4) as p:
        res = p.map(_explore_job, jobs)
    for r in res: log(str(r))
    del os.environ["OMP_NUM_THREADS"]
    rr = json.load(open(os.path.join(HERE, "p6h_s4_upper.json")))["B=30,gamma=0.5,K=900"]
    k = [int(v) for v in rr["k"]] + [1, 1]; W = [[int(v) for v in row] + [0, 0] for row in rr["W"]] + [[0] * 32, [0] * 32]
    Z = {tuple(int(t) for t in s_.split(",")): int(v) for s_, v in rr["Z"].items() if int(v)}
    _, _, r = run_two_probe(32, sum(k), rr["SC"], k, W, Z, L=20)
    t = {"B": 32, "secs_pass1": r["secs_pass1"], "secs_pass2": r["secs_pass2"], "n_near": r["n_near"]}
    log(str(t))
    save("exploration", {"note": "float LP exploration, not a verdict", "runs": res, "timing_B32_two_probe_enumerator": t})


def sec_finish():
    d = json.load(open(OUT)); res = {}
    big = json.load(open(os.path.join(HERE, "p6h_big_cert.json")))
    cert = json.load(open(os.path.join(HERE, "p6h_cert.json")))["results"]
    s4c = json.load(open(os.path.join(HERE, "p6h_s4_cert.json")))
    for key, lk, bk in (("B36_mu1", "beta=1/2,x=1,G=1200", "S2_beta1_2_B36"), ("B39_mu3_2", "beta=2/5,x=1,G=1200", "S3_beta2_5_B39")):
        if "up:" + key in d and "lower" in d:
            U = Fr(d["up:" + key]["U_exact"]); L = Fr(d["lower"][lk]["L_G_exact"])
            res[bk] = {"U_mine": str(U), "U_equals_claimed": str(U) == big[bk]["U_exact"], "L_mine": str(L),
                       "U_lt_2L": bool(U < 2 * L), "ratio": float(U / L), "vmin_equal": d["up:" + key]["vmin"] == big[bk]["A_vertex_min"],
                       "near_equal": d["up:" + key]["n_near"] == big[bk]["A_near"]}
    for key in ("B24_beta2_5_dopt", "B24_beta1_2", "B24_beta2_5_gate"):
        if "up:" + key in d:
            U = Fr(d["up:" + key]["U_exact"]); thr = Fr(cert[key]["threshold"])
            res[key] = {"U_mine": str(U), "U_equals_claimed": str(U) == cert[key]["U_exact"], "U_lt_threshold": bool(U < thr),
                        "threshold": str(thr), "ratio_to_threshold": float(U / thr),
                        "vmin_equal": d["up:" + key]["vmin"] == cert[key]["vertex_min_int"]}
    for key, ck in (("B=24,gamma=0.5,K=722", "S4_B24_g05"), ("B=30,gamma=0.5,K=900", "S4_B30"), ("B=20,gamma=0.5,K=601", "S4_B20_g05"),
                    ("B=16,gamma=0.5,K=480", "test_B16"), ("B=12,gamma=0.5,K=239", "test_B12")):
        if "s4:" + key in d:
            U = Fr(d["s4:" + key]["U2_exact"])
            res[ck] = {"U2_mine": str(U), "U2_equals_claimed": str(U) == s4c[ck]["U2_exact"], "U2_lt_1/54": bool(U < Fr(1, 54)),
                       "near_equal": d["s4:" + key]["n_near"] == s4c[ck]["near"]}
    save("finish", res)
    for k, v in res.items():
        log("%s: %s" % (k, v))


if __name__ == "__main__":
    sec = sys.argv[1]
    if sec == "selftest": sec_selftest()
    elif sec == "lower": sec_lower()
    elif sec == "gridlp": sec_gridlp()
    elif sec == "up": [sec_up(k) for k in sys.argv[2:]]
    elif sec == "s4": [sec_s4(k) for k in sys.argv[2:]]
    elif sec == "s4lp": [sec_s4lp(k) for k in sys.argv[2:]]
    elif sec == "explore": sec_explore()
    elif sec == "finish": sec_finish()
    else: raise SystemExit("unknown section")
