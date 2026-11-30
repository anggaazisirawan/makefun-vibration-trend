import json,math,os,sys
Q=lambda a,p:(lambda s,k:(s[int(k)]+ (s[min(int(k)+1,len(s)-1)]-s[int(k)])*(k-int(k))))(sorted(a),(len(a)-1)*p)
def md(a):return Q(a,.5)
def an(t,v):
 A=[(a,b)for a,b in zip(t,v)if b>Q(v,.75)/8]or list(zip(t,v));K=[]
 for i,(a,b)in enumerate(A):
  w=[A[j][1]for j in range(max(0,i-3),min(len(A),i+4))if abs(j-i)>1]
  if len(w)>1 and b>2.5*md(w)and all(A[j][1]<.55*b for j in(i-1,i+1)if 0<=j<len(A)):continue
  K.append((a,b))
 A=K if len(K)>7 else A
 if len(A)<15 or A[-1][0]-A[0][0]<14:return'i',None
 t0,t1=A[0][0],A[-1][0];sp=t1-t0;st=max(.5,sp/160);h=min(4,max(2.5,sp/40))
 G=[];j=0
 for i in range(int(sp/st)+1):
  g=t0+i*st
  while j<len(A)and A[j][0]<g-h:j+=1
  k=j;w=[]
  while k<len(A)and A[k][0]<=g+h:w.append(math.log(A[k][1]));k+=1
  if len(w)>1:G.append((g,Q(w,.7)))
 if len(G)<10:return'i',None
 X=[p[0]for p in G];Y=[p[1]for p in G];m=len(Y);h2=2
 Y=[md(Y[max(0,i-h2):min(m,i+h2+1)])for i in range(m)]
 pe=md(Y[:max(3,m//4)]);en=md(Y[-max(3,m//10):]);pk=max(range(m),key=lambda i:Y[i]);pt,pl=X[pk],Y[pk]
 lo=[y for x,y in G if pt-max(30,.12*sp)<=x<=pt-4];plc=md(lo)if len(lo)>2 else pe
 bk=[y for x,y in G if t1-.26*sp<=x<=t1-.20*sp];bm=md(bk)if bk else pe
 def sn(z):
  for i,(a,b)in enumerate(A):
   if a>=z:return a if not i else (A[i-1][0]+a)/2
  return A[-1][0]
 def dp(lv,hd,s=0.,f=.08):
  w=max(3,int(f*m))
  for k in range(m):
   if X[k]>=s and Y[k]>=lv and all(y>=hd for y in Y[k:min(m,k+w)]):return X[k]
 def cf(on,k=0):
  p=[a for a,b in A if a<on];q=[a for a,b in A if a>=on]
  if len(p)<6 or p[-1]-p[0]<10 or len(q)<7 or q[-1]-q[0]<14:return 0
  if k:
   e=[b for a,b in A if on<=a<=on+14];l=[b for a,b in A if a>=t1-14]
   if e and l and not(md(e)>1.2*md([b for a,b in A])and md(l)<1.35*md(e)):return 0
  return 1
 if en-pe>math.log(1.3)and en-bm>math.log(1.18)and(pt>=t1-.25*sp or en>=pl-math.log(1.15)):
  z=dp(pe+math.log(1.22),pe+math.log(1.08));o=sn(z)if z is not None else None
  return('r',o)if o is not None and cf(o)else('i',None)
 u=pl-plc
 if u>math.log(1.35)and pt<t1-.05*sp and(pl-en)/u>=.45:
  z=dp(plc+.38*u,plc+.15*u,max(t0,pt-40),.04);o=sn(z)if z is not None else None
  return('s',o)if o is not None and cf(o,1)else('i',None)
 B=None
 for k in range(4,m-4):
  a,b=Y[:k],Y[k:];ma,mb=md(a),md(b);e=sum((x-ma)**2 for x in a)+sum((x-mb)**2 for x in b)
  if B is None or e<B[0]:B=(e,k,ma,mb)
 if B and B[3]-B[2]>math.log(1.15)and en-B[2]>math.log(1.13):
  k=B[1];i=[n for n,(a,b)in enumerate(A)if X[max(0,k-8)]<=a<=X[min(m-1,k+8)]]
  o=None
  if len(i)>5:
   sd=max(1,len(i)//60);bs=None
   for p in range(3,len(i)-2,sd):
    l=[A[j][1]for j in i[max(0,p-40):p][-24:]];r=[A[j][1]for j in i[p:p+40][:24]]
    if len(l)>2 and len(r)>2:
     s=math.log(md(r)/md(l))
     if bs is None or s>bs[0]:bs=(s,i[p])
   if bs:o=(A[bs[1]-1][0]+A[bs[1]][0])/2
  if o is None:o=sn(dp((B[2]+B[3])/2,(B[2]+B[3])/2)or t0)
  return('t',o)if o is not None and cf(o)else('i',None)
 tl=[b for a,b in A if a>=t1-8];bs=[b for a,b in A if t1-30<=a<=t1-10]
 if 1<=len(tl)<=8 and len(bs)>3 and md(tl)>1.4*md(bs):return'i',None
 return'n',None
def sv(i,o):
 d=json.loads(open(i).read());l,z=an(d['timestamps'],d['values'])
 if l in'in' or z is None:z=None
 else:z=round(min(max(float(z),d['timestamps'][0]),d['timestamps'][-1]),4)
 open(o,'w').write(json.dumps({'label':{'r':'sustained_rise','s':'spike_recovery','t':'step_stable','n':'no_change','i':'insufficient_data'}[l],'onset_time':z},separators=(',',':'))+'\n')
a=sys.argv;ind=os.environ.get('MAKEFUN_INPUT_DIR','/input');out=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
if len(a)>2:sv(a[1],a[2])
elif len(a)>1:
 n=os.path.basename(a[1]);s=n[:-3]if n.endswith('.in')else os.path.splitext(n)[0];sv(a[1]if n.endswith('.in')else ind+'/'+s+'.in',out+'/'+s+'.out')
else:
 for f in sorted(x for x in os.listdir(ind)if x.endswith('.in'))or['main.in']:sv(ind+'/'+f,out+'/'+f[:-3]+'.out')
