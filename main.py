"""Vibration trend classification (v7.1, dokumentasi saja; logika = v7).

Algoritma, ringkas: nilai diubah ke log agar rasio jadi selisih; celah log
terbesar memisahkan lantai bawah/atas (floor F) bila celah >= 0.4, ekor atas
>= 15 titik dan >= 25% data. Di atas lantai, change-point dicari dengan
median jendela (baseline 6 titik pertama, ambang robust dari MAD selisih)
plus penyempurnaan lompatan resolusi penuh; n > 300 di-binning ke 300 titik
lalu onset disempurnakan ke resolusi penuh. Lonjakan sementara yang kembali
ke baseline -> spike_recovery; kenaikan bertahan -> step_stable; kenaikan
bertahap tanpa lompatan -> sustained_rise; tanpa perubahan -> no_change;
terlalu sedikit titik -> insufficient_data. Input valid: values positif
hingga (RULES.txt); onset_time = titik tengah dua timestamp di sekitar
lompatan. Hanya komentar/docstring yang ditambah di v7.1, tanpa ubahan logika.
"""
import math,os
from json import*
from statistics import median as D
a="insufficient_data";s="spike_recovery"
# Bagian kunci (komentar saja, tanpa ubahan logika):
# 1. Floor: celah log terbesar -> F memisahkan lantai bawah/atas; OL = overlap
#    rentang waktu kedua lantai, dipakai gerbang fallback tanpa-floor.
# 2. A(F): deteksi spike 8 titik ke depan dulu, lalu change-point L1 (median
#    kiri/kanan, disempurnakan C = jumlah |deviasi median|), lalu klasifikasi
#    ekor: turun kembali -> spike_recovery, naik lanjut -> sustained_rise,
#    lompatan tajam bertahan -> step_stable.
# 3. Fallback: bila A(F) = no_change, coba A(-inf) dan terima hanya bila
#    gerbang median/overlap lolos — mencegah spike disangka no_change.
# 4. IO: baca tiap *.in di MAKEFUN_INPUT_DIR, tulis *.out berisi label +
#    onset_time (kunci JSON eksplisit, urutan kunci input tidak berpengaruh).
def f(t,v):
 V=[math.log(y)for y in v];l=sorted(V);g,b=max([(l[i+1]-l[i],i)for i in range(len(l)-1)]+[(0,-1)]);F=-1e9;OL=-1e9
 if g>=.4 and(c:=len(l)-b-1)>=15 and c>=.25*len(l):
  L=[x for x,y in zip(t,V) if y<=l[b]];H=[x for x,y in zip(t,V) if y>l[b]]
  OL=min(max(L),max(H))-max(min(L),min(H))
  if OL>.2*(t[-1]-t[0]) or D(l[b+1:])-l[b]>=1.5:F=l[b]
 def A(F):
  T=[x for x,y in zip(t,V) if y>F];Y=[y for y in V if y>F];n=len(Y)
  if n<15 or T[-1]-T[0]<14:return[a,None]
  S=T;H=Y;u=1
  if n>300:u=(n+299)//300;T=T[::u];Y=Y[::u];n=len(Y)
  B=D(Y[:6]);d=[b-a for a,b in zip(Y,Y[1:])];e=D(d);R=max(.15,2.1*D(abs(x-e)for x in d))
  def W(k,L):
   j=k-1
   while j>1 and max(Y[j],Y[j-1])>L:j-=1
   return j
  def J(jd,kd,z):
   if u==1:return None
   h=B+.1*z;lo=jd*u;hi=min((kd+1)*u,len(H)-1);c=[i for i in range(lo,hi)if i+2<len(H)and H[i+2]>h]
   if not c:return None
   q=max(c,key=lambda i:H[i+1]-H[i])
   return(S[q]+S[q+1])/2 if H[q+1]-H[q]>=.35*z else None
  def G(k,L):
   j=k-1
   while j>1 and max(H[j],H[j-1])>L:j-=1
   while j+2<len(H)and H[j+1]<=L and H[j+2]<=L:j+=1
   return j
  for i in range(8,n-11):
   if T[i+7]-T[i]>=1:
    w,p,q=D(Y[i:i+8]),D(Y[max(0,i-10):i]),D(Y[i+8:]);e=w-p
    if e>max(.35,R+.15) and q-p<.55*e:
     j=W(i,p+.15*e);o=(T[j]+T[j+1])/2;r=J(j,i,e)
     return[s,r if r is not None else o]
  e,k=max((D(Y[K:])-D(Y[:K]),K)for K in range(6,n-1))
  if e<=R:return["no_change",None]
  def C(K):
   m=D(Y[:K]);M=D(Y[K:]);return sum(abs(y-m)for y in Y[:K])+sum(abs(y-M)for y in Y[K:])
  k1=min(range(6,n-1),key=C)
  if C(k1)<=.5*C(k):k=k1
  elif 3<=abs(k1-k)<=15:
   z1=D(Y[k1:])-B;iu=k1*u
   if 0<iu<len(H)-2 and H[iu]-H[iu-1]>=max(.35*z1,3*R) and H[iu+1]>B+.1*z1 and H[iu+2]>B+.1*z1:k=k1
  P=D(Y[max(0,k-8):k])-B
  if n-k<=5 and P<=.5*R and T[-1]-(T[k-1]+T[k])/2<7:return[a,None]
  if n-k<7 and T[-1]-T[k]<7 and P<=.5*R:return[a,None]
  d2=D(Y[k:])-B;j=W(k,B+.1*d2);o=(T[j]+T[j+1])/2;r=J(j,k,d2)
  if r is not None:o=r
  elif u==1:
   jj=G(k,B+.1*d2);o=(S[jj]+S[jj+1])/2 if jj+1<len(S)else S[jj]
  Q=Y[j+1:];m=len(Q)//3 or 1
  if len(Q)>2:
   E,M,Q2=D(Q[:m]),D(Q[m:2*m]),D(Q[2*m:])
   if Q2-B<.5*(E-B) and E-B>R:return[s,o]
   if Q2-M>.1 and Q2-E>.12:return["sustained_rise",o]
  bd,bj=max((Y[i+1]-Y[i],i)for i in range(j,min(n-1,k+2)))
  if bd<.35*d2:return["step_stable",o]
  if u>1:
   h=B+.1*d2;lo=min(j*u,len(H)-2);hi=min((bj+2)*u,len(H)-1);c=[i for i in range(lo,hi)if i+2<len(H)and H[i+2]>h]
   if c:
    q=max(c,key=lambda i:H[i+1]-H[i]);return["step_stable",(S[q]+S[q+1])/2]
  return["step_stable",(T[bj]+T[bj+1])/2]
 r=A(F)
 if r[0]=="no_change" and F>-1e9:
  q=A(-1e9)
  if q[0]not in("no_change",a) and(abs(D(V[-6:])-D(V[:6]))>.35 or OL<=.2*(t[-1]-t[0])):r=q
  elif q[0]==s and max(V)-D(V[:6])>.35 and abs(D(V[-6:])-D(V[:6]))<=.35 and max(V)-D(V[:6])>D(V[:6])-D(l[:6]):r=q
 return r
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=1)
for x in os.listdir(I):
 if".in"in x:
  d=load(open(I+"/"+x));r=f(d["timestamps"],d["values"]);open(O+"/"+x[:-3]+".out","w").write(dumps({"label":r[0],"onset_time":r[1]})+"\n")
