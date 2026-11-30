import json,os
from math import log,exp
from statistics import median as D
def f(t,v):
 l=sorted(map(log,v));g=0;b=-1
 for i in range(len(l)-1):
  d=l[i+1]-l[i]
  if d>g:g,b=d,i
 F=0
 if g>=.4 and len(l)-b-1>=15 and len(l)-b-1>=.25*len(l):
  q=exp(l[b]);L=[x for x,y in zip(t,v) if y<=q];H=[x for x,y in zip(t,v) if y>q]
  if min(max(L),max(H))-max(min(L),min(H))>.2*(t[-1]-t[0]) or D(l[b+1:])-l[b]>=1.5:F=q
 A=[(x,log(y)) for x,y in zip(t,v) if y>F];T=[x for x,_ in A];Y=[y for _,y in A];n=len(Y)
 if n<15 or T[-1]-T[0]<14:return["insufficient_data",None]
 if n>300:T=T[::(n+299)//300];Y=Y[::(n+299)//300];n=len(Y)
 B=D(Y[:6]);d=[Y[i+1]-Y[i] for i in range(n-1)];R=max(.15,2.096*D([abs(x-D(d)) for x in d]));S=[D(Y[max(0,i-1):i+2]) for i in range(n)]
 def W(k,L):
  j=k-1
  while j>1 and not(S[j]<=L and S[j-1]<=L):j-=1
  return j
 for i in range(8,n-8):
  if T[i+7]-T[i]>=1 and len(Y[i+8:])>=4:
   w=D(Y[i:i+8]);p=D(Y[max(0,i-10):i]);q=D(Y[i+8:]);e=w-p
   if e>max(.35,R+.15) and q-p<.55*e:j=W(i,p+.15*e);return["spike_recovery",(T[j]+T[j+1])/2]
 k=max(range(6,n-1),key=lambda K:D(Y[K:])-D(Y[:K]));e=D(Y[k:])-D(Y[:k])
 if e<=R:return["no_change",None]
 P=D(Y[max(0,k-8):k])-B
 if n-k<=5 and P<=.5*R and T[-1]-(T[k-1]+T[k])/2<7:return["insufficient_data",None]
 if n-k<7 and T[-1]-T[k]<7 and P<=.5*R:return["insufficient_data",None]
 j=W(k,B+.1*(D(Y[k:])-B));o=(T[j]+T[j+1])/2;Q=Y[j+1:];m=max(1,len(Q)//3)
 E,M,Q2=D(Q[:m]),D(Q[m:2*m]),D(Q[2*m:])
 if Q2-B<.5*(E-B) and E-B>R:return["spike_recovery",o]
 if Q2-M>.1 and Q2-E>.12:return["sustained_rise",o]
 d2=D(Y[k:])-B;bj=max(range(j,min(n-1,k+2)),key=lambda i:S[i+1]-S[i])
 return["step_stable",o if S[bj+1]-S[bj]<.35*d2 else (T[bj]+T[bj+1])/2]
I=os.environ.get("MAKEFUN_INPUT_DIR","/input");O=os.environ.get("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=True)
for x in sorted(os.listdir(I)):
 if x.endswith(".in"):
  d=json.load(open(I+"/"+x));r=f(d["timestamps"],d["values"]);open(O+"/"+x[:-3]+".out","w").write(json.dumps(dict(label=r[0],onset_time=r[1]))+"\n")
