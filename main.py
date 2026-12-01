import math,os
from json import*
from statistics import median as D
a="insufficient_data";s="spike_recovery";z="step_stable";y="no_change"
def f(t,v):
 if not v:return[a,None]
 V=[math.log(y)for y in v];l=sorted(V);g,b=max([(l[i+1]-l[i],i)for i in range(len(l)-1)]or[(0,-1)]);F=OL=-1e9
 if g>=.4 and(c:=len(l)-b-1)>=15 and 4*c>=len(l):
  L=[x for x,y in zip(t,V) if y<=l[b]];H=[x for x,y in zip(t,V) if y>l[b]]
  OL=min(L[-1],H[-1])-max(L[0],H[0])
  if OL>.2*(t[-1]-t[0]) or D(l[b+1:])-l[b]>=1.5:F=l[b]
 def A(F):
  T=[x for x,y in zip(t,V) if y>F];Y=[y for y in V if y>F];n=len(Y)
  if n<15 or T[-1]-T[0]<14:return[a,None]
  S=T;H=Y;u=1
  if n>300:u=-(-n//300);T,Y=T[::u],Y[::u];n=len(Y)
  B=D(Y[:6]);d=[b-a for a,b in zip(Y,Y[1:])];e=D(d);R=max(.15,2.1*D(abs(x-e)for x in d))
  def W(k,L):return W(k-1,L)if k>2 and(Y[k-1]>L or Y[k-2]>L)else k-1
  for i in range(8,n-11):
   if T[i+7]-T[i]>=1:
    w,p,q=D(Y[i:i+8]),D(Y[max(0,i-10):i]),D(Y[i+8:]);e=w-p
    if e>max(.35,R+.15) and q-p<.55*e:
     j=W(i,p+.15*e);o=(T[j]+T[j+1])/2
     return[s,o]
  e,k=max((D(Y[K:])-D(Y[:K]),K)for K in range(6,n-1))
  if e<=R:return[y,None]
  def C(K):m=D(Y[:K]);M=D(Y[K:]);return sum(abs(y-m)for y in Y[:K])+sum(abs(y-M)for y in Y[K:])
  k1=min(range(6,n-1),key=C)
  if C(k1)<=C(k)/2:k=k1
  elif 3<=abs(k1-k)<=15:
   z1=D(Y[k1:])-B;iu=k1*u
   if 0<iu<len(H)-2 and H[iu]-H[iu-1]>=max(.35*z1,3*R) and min(H[iu+1],H[iu+2])>B+.1*z1:k=k1
  P=D(Y[max(0,k-8):k])-B
  if n-k<=5 and 2*P<=R and T[-1]-(T[k-1]+T[k])/2<7:return[a,None]
  d2=D(Y[k:])-B;h=B+.1*d2;j=W(k,h);o=(T[j]+T[j+1])/2
  if u==1:
   jj=W(k,h)
   while jj+2<len(H)and max(H[jj+1],H[jj+2])<=h:jj+=1
   o=(S[jj]+S[jj+1])/2
  Q=Y[j+1:];m=len(Q)//3
  if len(Q)>2:
   E,M,Q2=D(Q[:m]),D(Q[m:2*m]),D(Q[2*m:])
   if Q2-B<.5*(E-B) and E-B>R:return[s,o]
   if Q2-M>.1 and Q2-E>.12:return["sustained_rise",o]
  bd,bj=max((Y[i+1]-Y[i],i)for i in range(j,min(n-1,k+2)))
  if bd<.35*d2:return[z,o]
  if u>1:
   N=len(H)-2;lo=min(j*u,N);hi=min((bj+2)*u,N)
   if hi>lo:
    q=max(range(lo,hi),key=lambda i:H[i+1]-H[i]);return[z,(S[q]+S[q+1])/2]
  return[z,(T[bj]+T[bj+1])/2]
 r=A(F);p=D(V[:6]);w=D(V[-6:]);m=max(V)
 if r[0]==y and F>-1e9:
  q=A(-1e9)
  if q[0]not in(y,a) and(abs(w-p)>.35 or OL<=.2*(t[-1]-t[0])):r=q
  elif q[0]==s and m-p>.35 and abs(w-p)<=.35 and m-p>p-D(l[:6]):r=q
 return r
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=1)
for x in os.listdir(I):
 if".in"in x:
  d=load(open(I+"/"+x));r=f(d["timestamps"],d["values"]);open(O+"/"+x[:-2]+"out","w").write(dumps({"label":r[0],"onset_time":r[1]}))
