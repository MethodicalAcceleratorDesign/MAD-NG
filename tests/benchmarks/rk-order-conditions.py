from pathlib import Path
import math,itertools,json
source=(Path(__file__).resolve().parents[2]/'src/madl_rkint.mad').read_text()
levels={1:[()]}
size=lambda t:1+sum(size(c) for c in t)
def gamma(t):return size(t)*math.prod(gamma(c) for c in t)
for n in range(2,9):
 forest=sum((levels[k] for k in range(1,n)),[])
 forest.sort(key=lambda t:(size(t),str(t)))
 children=[]
 def partition(start,left,current):
  if left==0:children.append(tuple(current));return
  for i in range(start,len(forest)):
   t=forest[i];nt=size(t)
   if nt>left:break
   partition(i,left-nt,current+[t])
 partition(0,n-1,[]);levels[n]=children
results=[]
for order in [6,8]:
 data=source.split(f'M.rk{order} = tableau(')[1].split('\n)')[0]
 q=math.sqrt(21)
 c,rows,b=eval('('+data.replace('{','[').replace('}',']')+')',{'__builtins__':{}},{'q':q,'cm':.5-q/14,'cp':.5+q/14})
 n=len(b);A=[[0.]*n for _ in range(n)]
 for i,row in enumerate(rows,1):A[i][:len(row)]=row
 cerr=max(abs(sum(a)-ci) for a,ci in zip(A,c));cache={():[1.]*n}
 def phi(t):
  if t not in cache:
   cache[t]=[math.prod(sum(A[i][j]*phi(child)[j] for j in range(n)) for child in t) for i in range(n)]
  return cache[t]
 errors=[]
 for k in range(1,order+1):
  for t in levels[k]:
   exact=1/gamma(t);value=sum(bi*pi for bi,pi in zip(b,phi(t)))
   errors.append(abs(value-exact))
 result=dict(order=order,conditions=len(errors),stage_consistency_error=cerr,max_absolute_order_error=max(errors))
 print(result);results.append(result)
 assert cerr<1e-13 and max(errors)<1e-13
print(json.dumps(results,indent=2))
