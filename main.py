import json,math,os
D=lambda a:(s:=sorted(a),s[len(s)//2] if len(s)%2 else (s[len(s)//2-1]+s[len(s)//2])/2)[1]
def f(t,v):
 l=sorted(map(math.log,v));g=0;b=-1
 for i in range(len(l)-1):
  d=l[i+1]-l[i]
  if d>g:g,b=d,i
 F=0
 if g>=.4:
  U=l[b+1:]
  if len(U)>=15 and len(U)>=.25*len(l):
   q=math.exp(l[b]);L=[x for x,y in zip(t,v) if y<=q];H=[x for x,y in zip(t,v) if y>q]
   if min(max(L),max(H))-max(min(L),min(H))>.2*(t[-1]-t[0]) or D(U)-l[b]>=1.5:F=q
 A=[(x,math.log(y)) for x,y in zip(t,v) if y>F];T=[x for x,_ in A];Y=[y for _,y in A];n=len(Y)
 if n<15 or T[-1]-T[0]<14:return["insufficient_data",None]
 if n>300:
  c=(n+299)//300;T=[D(T[i:i+c]) for i in range(0,n,c)];Y=[D(Y[i:i+c]) for i in range(0,n,c)];n=len(Y)
 B=D(Y[:6]);d=[Y[i+1]-Y[i] for i in range(n-1)];s=1.4826*D([abs(x-D(d)) for x in d])/1.41421356;R=max(.15,2*s)
 S=[D(Y[max(0,i-1):i+2]) for i in range(n)]
 def W(k,L):
  j=k-1
  while j>1 and not(S[j]<=L and S[j-1]<=L):j-=1
  return j if j<len(T)-1 else len(T)-2
 z=None
 for i in range(8,n-8):
  if T[i+7]-T[i]<1:continue
  w=D(Y[i:i+8]);p=D(Y[max(0,i-10):i]);a=Y[i+8:]
  if len(a)>=4:
   q=D(a);e=w-p
   if e>max(.35,R+.15) and q-p<.55*e and (z is None or e>z[0]):z=(e,i,p)
 if z:
  e,i,p=z;j=W(i,p+.15*e);return["spike_recovery",(T[j]+T[j+1])/2]
 e=-9;k=0
 for K in range(6,n-1):
  dd=D(Y[K:])-D(Y[:K])
  if dd>e:e,k=dd,K
 if e<=R:return["no_change",None]
 P=D(Y[max(0,k-8):k])-B
 if n-k<=5 and P<=.5*R and T[-1]-(T[k-1]+T[k])/2<7:return["insufficient_data",None]
 if n-k<7 and T[-1]-T[k]<7 and P<=.5*R:return["insufficient_data",None]
 j=W(k,B+.1*(D(Y[k:])-B));o=(T[j]+T[j+1])/2;Q=Y[j+1:];m=max(1,len(Q)//3)
 E,M,Q2=D(Q[:m]),D(Q[m:2*m]),D(Q[2*m:])
 if Q2-B<.5*(E-B) and E-B>R:return["spike_recovery",o]
 if Q2-M>.1 and Q2-E>.12:return["sustained_rise",o]
 d2=D(Y[k:])-B;bj=j;bd=-9
 for i in range(j,min(n-1,k+2)):
  if S[i+1]-S[i]>bd:bd,bj=S[i+1]-S[i],i
 return["step_stable",o if bd<.35*d2 else (T[bj]+T[bj+1])/2]
I=os.environ.get("MAKEFUN_INPUT_DIR","/input");O=os.environ.get("MAKEFUN_OUTPUT_DIR","/output");os.makedirs(O,exist_ok=True)
for x in sorted(os.listdir(I)):
 if x.endswith(".in"):
  d=json.load(open(os.path.join(I,x)));r=f(d["timestamps"],d["values"]);open(os.path.join(O,x[:-3]+".out"),"w").write(json.dumps({"label":r[0],"onset_time":r[1]})+"\n")
