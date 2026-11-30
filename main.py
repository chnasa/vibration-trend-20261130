import math,os
from json import*
from statistics import median as D
a="insufficient_data";s="spike_recovery"
def f(t,v):
 V=[math.log(y)for y in v];l=sorted(V);g,b=max([(l[i+1]-l[i],i)for i in range(len(l)-1)]+[(0,-1)]);F=-1e9;OL=-1e9
 if g>=.4 and(c:=len(l)-b-1)>=15 and c>=.25*len(l):
  L=[x for x,y in zip(t,V) if y<=l[b]];H=[x for x,y in zip(t,V) if y>l[b]]
  OL=min(max(L),max(H))-max(min(L),min(H))
  if OL>.2*(t[-1]-t[0]) or D(l[b+1:])-l[b]>=1.5:F=l[b]
 def A(F):
  T=[x for x,y in zip(t,V) if y>F];Y=[y for y in V if y>F];n=len(Y)
  if n<15 or T[-1]-T[0]<14:return[a,None]
  if n>300:u=(n+299)//300;T=T[::u];Y=Y[::u];n=len(Y)
  B=D(Y[:6]);d=[b-a for a,b in zip(Y,Y[1:])];e=D(d);R=max(.15,2.1*D(abs(x-e)for x in d))
  def W(k,L):
   j=k-1
   while j>1 and max(Y[j],Y[j-1])>L:j-=1
   return j
  for i in range(8,n-11):
   if T[i+7]-T[i]>=1:
    w,p,q=D(Y[i:i+8]),D(Y[max(0,i-10):i]),D(Y[i+8:]);e=w-p
    if e>max(.35,R+.15) and q-p<.55*e:j=W(i,p+.15*e);return[s,(T[j]+T[j+1])/2]
  e,k=max((D(Y[K:])-D(Y[:K]),K)for K in range(6,n-1))
  if e<=R:return["no_change",None]
  P=D(Y[max(0,k-8):k])-B
  if n-k<=5 and P<=.5*R and T[-1]-(T[k-1]+T[k])/2<7:return[a,None]
  if n-k<7 and T[-1]-T[k]<7 and P<=.5*R:return[a,None]
  d2=D(Y[k:])-B;j=W(k,B+.1*d2);o=(T[j]+T[j+1])/2;Q=Y[j+1:];m=len(Q)//3 or 1
  if len(Q)>2:
   E,M,Q2=D(Q[:m]),D(Q[m:2*m]),D(Q[2*m:])
   if Q2-B<.5*(E-B) and E-B>R:return[s,o]
   if Q2-M>.1 and Q2-E>.12:return["sustained_rise",o]
  bd,bj=max((Y[i+1]-Y[i],i)for i in range(j,min(n-1,k+2)))
  return["step_stable",o if bd<.35*d2 else(T[bj]+T[bj+1])/2]
 r=A(F)
 if r[0]=="no_change" and F>-1e9:
  q=A(-1e9)
  if q[0]not in("no_change",a) and(abs(D(V[-6:])-D(V[:6]))>.35 or OL<=.2*(t[-1]-t[0])):r=q
  elif q[0]==s and max(V)-D(V[:6])>.35 and abs(D(V[-6:])-D(V[:6]))<=.35 and max(V)-D(V[:6])>D(V[:6])-D(l[:6]):r=q
 return r
I=os.getenv("MAKEFUN_INPUT_DIR","/input");O=os.getenv("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=1)
for x in os.listdir(I):
 if".in"in x:
  r=f(*load(open(I+"/"+x)).values());open(O+"/"+x[:-3]+".out","w").write(dumps({"label":r[0],"onset_time":r[1]})+"\n")
