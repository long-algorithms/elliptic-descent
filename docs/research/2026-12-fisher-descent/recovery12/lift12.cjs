// Exact Fisher 12 and 16 Kummer quotient and affine solver. No third-party modules.
"use strict";

function verifySystem(certificate,entry=12) {
if(entry!==12 && entry!==16) throw Error("unknown row");
const other=entry===16;
const omitted=other?5981n:203659n;
const conics=Object.fromEntries(certificate.norms.map(([n,...v])=>[n,v]));
const probes=certificate.probes;

// Rational square labels, Hilbert symbols and norm-space elimination.
const b=(()=>{
let [D,A,B,S]=other?
  [288950584484881n,2682066539275778964111905098277123161n,
   5421473697791115239050478669166393799974000144027411559510486886400000n,
   [0,2,3,5,7,11,17,23,47,59,61,89,139,2069,5981,442271]]:
  [828680528299n,31152068639481178847300780133884584n,
   117533315434626004468570673570638487670653258457679768581125850000n,
   [0,2,3,5,7,13,19,29,43,73,89,251,401,23059,203659]];
S=S.map(BigInt);
const C=A*A-4n*B;
function assert(b,msg="assert"){if(!b) throw Error(msg)}
function sqrt(x){assert(x>=0n); if(x<=1n)return x; let t=1n<<BigInt((x.toString(2).length+1)>>1);while(1){let v=(t+x/t)>>1n;if(t<=v)return t;t=v}}
let R=sqrt(C/D);assert(R*R*D==C)
let abs=x=>x<0n?-x:x;
function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a)}
function mod(a,p){let u=a%p;return u<0n?u+p:u}
function pow(a,n,p){let x=1n;for(a=mod(a,p);n;n>>=1n,a=a*a%p)if(n&1n)x=x*a%p;return x}
function inv(a,p){let x=1n,y=0n,r=p;while(r){let t=a/r;[a,r]=[r,a%r];[x,y]=[y,x-t*y]}assert(abs(a)==1n);return mod(a*x,p)}
function val(a,p){if(!a)return 1e6;let v=0;while(!(a%p)){v++;a/=p}return v}
function label(a,p){assert(a);if(!p)return +(a<0n);let v=val(a,p),u=a/(p**BigInt(v));return p==2n? (v&1)+Number(mod(u,8n)-1n):(v&1)+2*Number(pow(u,(p-1n)/2n,p)!=1n)}
function hil(a,b,p){
 if(!p)return +(a<0n&&b<0n)
 let r=val(a,p),s=val(b,p),x=a/p**BigInt(r),y=b/p**BigInt(s);
 if(p==2n)return Number((((x-1n)*(y-1n))/4n+BigInt(r)*(y*y-1n)/8n+BigInt(s)*(x*x-1n)/8n)&1n)
 return (Number((p-1n)/2n)*r*s+(label(x,p)>>1)*s+(label(y,p)>>1)*r)&1
}
function kernel(cols){let m=new Map,out=[]
 for(let [i,w] of cols.entries()){
 let a=BigInt(w),s=1n<<BigInt(i);while(a){let t=a&-a;if(!m.has(t)){m.set(t,[a,s]);break};let [b,r]=m.get(t);a^=b;s^=r}if(!a)out.push(s)
 }return out}
function combine(v,b){return v.reduce((a,t,i)=>b>>BigInt(i)&1n?a*t:a,1n)}
function norms(P){let ds=[-1n,...P.slice(1)],cols=ds.map(t=>P.reduceRight((a,p)=>(a<<1n)+BigInt(hil(t,D,p)),0n));return kernel(cols).map(s=>combine(ds,s))}
function rad(n,p){if(p==2n)return n&1n;n=mod(n,p);if(!n)return n;assert(pow(n,(p-1n)/2n,p)==1n,"nonsquare");let h=p-1n,e=0;while(!(h&1n)){e++;h>>=1n}let u=2n;while(pow(u,(p-1n)/2n,p)==1n)u++;let a=pow(u,h,p),r=pow(n,(h+1n)/2n,p),b=pow(n,h,p)
 while(b!=1n){let i=0,t=b;while(t!=1n){t=t*t%p;i++}assert(i<e);let k=pow(a,1n<<BigInt(e-i-1),p);r=r*k%p;a=k*k%p;b=b*a%p;e=i}return r}
return {D,A,B,C,R,S,sqrt,abs,gcd,assert,mod,pow,inv,val,label,hil,kernel,combine,norms,rad}
})();

// In the quadratic algebra an element is an integral pair in the basis 1,r.
// The Hilbert test and the square-membership test are separate implementations.
const a=(function(b,G){
const {A,B,C,D,R,S,label,val,rad,inv,assert,norms,kernel,hil,gcd,abs}=b
function norm([a,b]){return a*a-D*b*b}
function mul([a,b],[c,d]){return [a*c+D*b*d,b*c+a*d]}
function hpair(g,h,p){
 let [x,y]=g,[a,b]=h,n=norm(h),m=norm(g);assert(m&&n)
 if(!b)return hil(m,a,p)
 if(!y)return hil(x,n,p)
 let u=y*b,l=(x*b-y*a)*b
 return !l?hil(-u,n,p):hil(l,n,p)^hil(m,-u*l,p)}
function coord(g,h,p){return hil(norm(g),norm(h),p)^hpair(g,h,p)}
function square(g,p){let [a,b]=g;let n=norm(g);assert(n)
 if(!b)return !label(a,p)||!label(a*D,p)
 if(label(n,p))return false
 if(!p)return a>0n
 let e=val(n,p)/2,r=0n,P=p**BigInt(e),u=n/(P*P)
 if(p===2n){for(r=1n;r<32n;r+=2n)if(!((r*r-u)%32n))break;assert(r<32n)}
 else r=rad(u,p)
 let w=a+r*P,v=a-r*P;if(val(w,p)>val(v,p))w=v
 assert(val(w,p)<=Math.min(val(a,p),e)+(p==2n?1:0))
 return !label(2n*w,p)||!label(2n*w*D,p)}
function globals(P){
 return [[-1n,0n],...P.slice(1).filter(p=>p!==omitted).map(p=>[p,0n]),...norms(P).map(n=>G[n].slice(0,2).map(BigInt))]}
function target(p){return !p?1:1+Number(!label(D,p))+Number(p===2n)}
function kum(z){return [2n*(z+A),-2n*R]}
function matrix(P,w){let gs=globals(P),rows=P.flatMap(p=>w[p].map(z=>[p,kum(BigInt(z))]))
 let cols=gs.map(g=>rows.reduceRight((s,[p,h])=>s*2n+BigInt(coord(g,h,p)),0n))
 return {rows,cols,rel:kernel(cols)}}
return {norm,mul,coord,hpair,square,globals,target,kum,matrix}
})(b,conics);

const m=(function(b,a,w){
let {D,A,B,C,R,S,gcd,kernel,label,hil,sqrt,abs,assert}=b
function product(gs,s){return gs.reduce((x,g,i)=>(s>>BigInt(i)&1n)?a.mul(x,g):x,[1n,0n])}
function splitSquare(g){let n=a.norm(g),[x,y]=g
 if(!y)return x>=0n&&(sqrt(x)**2n===x||sqrt(x*D)**2n===x*D)
 if(n<0n||sqrt(n)**2n!=n)return false
 let t=2n*(x+sqrt(n));return t>0n&&(sqrt(t)**2n==t||sqrt(t*D)**2n==t*D)}
function transpose(cols,n){return Array.from({length:n},(_,i)=>cols.reduceRight((x,c)=>x*2n+((c>>BigInt(i))&1n),0n))}
return {product,transpose,splitSquare}
})(b,a,probes);

// Lifts differing by the torsion image give one marked Selmer class.
const app=(function(b,a,m,W,conics) {
const {A,B,C,D,R,S,label,assert,hil,abs,norms,kernel,val,gcd,sqrt,mod,pow,rad,inv}=b
const {kum,coord,square,globals,target,mul,norm,matrix}=a
const {transpose,splitSquare,product}=m
const extras=other?[]:[25793,1780201,51721,17669]
const hex=x=>x.toString(16)
const masks=cs=>cs.map(hex)
function parity(s) {
  let v=0
  while(s){v^=1;s&=s-1n}
  return v
}
function local(g,p) {
  const basis=W[p].map(x=>kum(BigInt(x)))
  let index=-1
  for(let i=0;i<1<<basis.length;i++) {
    if(square(mul(g,product(basis,BigInt(i))),p)){
      assert(index<0,"dependent local probes")
      index=i
    }
  }
  return index
}
function encoding(P,values) {
  let word=0n,shift=0n
  for(const p of P){
    const g=values[p]
    assert(g&&g.length===2&&norm(g)!==0n,"invalid local pair at "+p)
    for(const z of W[p]) {
      word|=BigInt(coord(g,kum(BigInt(z)),p))<<shift
      shift++
    }
  }
  return word
}
function linear(cols,t) {
  const pivots=new Map()
  for(let i=0;i<cols.length;i++) {
    let c=cols[i],u=1n<<BigInt(i)
    while(c){
      let bit=c&-c
      if(!pivots.has(bit)){pivots.set(bit,[c,u]);break}
      const [v,w]=pivots.get(bit)
      c^=v;u^=w
    }
  }
  let result=0n
  while(t){
    let bit=t&-t
    assert(pivots.has(bit),"inhomogeneous obstruction")
    const [v,w]=pivots.get(bit)
    t^=v;result^=w
  }
  return result
}
function check(z) {
  const {P,G,cols,rows,right,left}=z
  const primes=P.slice(1)
  for(const p of primes){
    for(let i=2n;i*i<=p;i++)assert(p%i!==0n)
  }
  for(const x of [D,B,C]){
    let u=x
    for(let p of primes){
      if(x===D)assert(val(x,p)<2)
      while(!(u%p))u/=p
    }
    assert(u===1n)
  }
  assert(A*A-4n*B===D*R*R&&D%omitted===0n)
  for(const n of norms(P)){
    let [x,y,t]=conics[n].map(BigInt)
    assert(gcd(x,y)===1n&&x*x-D*y*y===n*t*t&&t!==0n)
    for(const p of P)assert(!hil(n,D,p))
  }
  for(let p of P){
    const basis=W[p].map(z=>kum(BigInt(z)))
    assert(basis.length===target(p))
    for(let z of W[p].map(BigInt)){
      if(z)assert(!label(2n*z*((z+A)**2n-C),p),"invalid Kummer probe")
    }
    assert(local([1n,0n],p)===0)
    for(const g of basis)for(const h of basis)assert(!coord(g,h,p))
    const pairingRows=basis.map(h=>G.reduceRight((v,g)=>2n*v+BigInt(coord(g,h,p)),0n))
    assert(!kernel(pairingRows).length,"local codimension")
  }
  assert(cols.length===rows.length&&cols.length===(other?25:P.length===S.length?24:26))
  assert(kernel(cols).length===3&&kernel(transpose(cols,rows.length)).length===3)
  assert(left.length===3&&right.length===3&&!kernel(left).length&&!kernel(right).length)
  for(let i=0;i<3;i++){
    const s=right[i],g=product(G,s)
    assert(!cols.reduce((v,h,k)=>v^((s>>BigInt(k)&1n)?h:0n),0n))
    assert(cols.every(c=>!parity(left[i]&c)))
    let d0=(other?[B,1226417483n,26093989n]:[B,-2807n,-6571815n])[i]
    const r=norm(g)*d0
    assert(r>0n&&sqrt(r)**2n===r)
    if(i===0)assert(splitSquare(mul(g,[2n*A,-2n*R])))
    if(i===2)assert(splitSquare(mul(g,other?[563838205569626603n,-11277025958n]:[818677172n,-7654n])))
  }
  for(const g of G){
    const t=encoding(P,Object.fromEntries(P.map(p=>[p,g])))
    let j=linear(cols,t)
    let h=product(G,j)
    for(const p of P)assert(local(mul(g,h),p)>=0)
  }
}
function system(extra=0) {
  assert(extra===0||extras.includes(extra))
  const P=extra?[...S,BigInt(extra)]:S
  const G=globals(P)
  const {cols,rows,rel}=matrix(P,W)
  assert(rel.length===3,"unexpected kernel dimension")
  const right=[rel[0]^rel[1]^rel[2],other?rel[0]^rel[2]:rel[1],rel[2]]
  const left=right.map(s=>{
    let mask=0n,i=0n
    const g=product(G,s)
    for(const p of P){
      const u=local(g,p)
      assert(u>=0,"nonlocal kernel vector")
      mask|=BigInt(u)<<i
      i+=BigInt(W[p].length)
    }
    return mask
  })
  return {P,G,cols,rows,left,right,extra}
}
function solve(z,t) {
  const {cols,left,right,G}=z
  assert(t>=0n&&t<1n<<BigInt(cols.length))
  const obs=left.map(m=>parity(m&t))
  if(obs.some(Boolean))return {obs}
  const u=linear(cols,t)
  let four=[u,u^right[1],u^right[2],u^right[1]^right[2]]
  const roots=four.map(s=>{
    for(let h of [s,s^right[0]]){
      assert(cols.reduce((v,c,i)=>v^((h>>BigInt(i)&1n)?c:0n),0n)===t)
    }
    return product(G,s)
  })
  return {obs,four,roots}
}
function record(z) {
  check(z)
  const {cols,right,left,extra}=z
  return {extra,columns:masks(cols),kernel:masks(right),obstructions:masks(left)}
}
function table(){
  return {format:1,curve:{A:String(A),B:String(B),d:String(D),s:String(R)},places:S.map(Number),
    norms:[...norms(S),...extras.map(p=>norms([...S,BigInt(p)]).at(-1))].map(n=>[String(n),...conics[n]]),
    probes:W,systems:[0,...extras].map(x=>record(system(x)))}
}
return {system,record,check,table,encoding,linear,solve,local}
})(b,a,m,probes,conics);

b.assert(JSON.stringify(app.table())===JSON.stringify(certificate),"certificate mismatch");
return {app,b,a,m};
}

function audit(certificate,entry=12) {
  const {app,b,a,m}=verifySystem(certificate,entry);
  let branches=0, membership=0, flips=[];
  for(const row of certificate.systems) {
    const h=app.system(row.extra), gs=h.G;
    const basis=p=>certificate.probes[p].map(s=>a.kum(BigInt(s)));
    let seed=(1n<<BigInt(gs.length))-1n;
    for(let j=0;j<20;j++){
      seed=(seed*48271n+1n)%2147483647n;
      let g=m.product(gs,seed), values={};
      for(const p of h.P) values[p]=a.mul(g,m.product(basis(p),seed+BigInt(j)+p));
      let result=app.solve(h,app.encoding(h.P,values));
      b.assert(result.four);
      for(const c of result.roots) for(const p of h.P) {
        b.assert(app.local(a.mul(c,values[p]),p)>=0);
        branches++;
      }
    }
    for(const p of h.P) for(let j=0;j<48;j++){
      const g=[BigInt(j*j*j-4),BigInt(21-j)], z=[BigInt(1-j),BigInt(j*j-37)];
      b.assert(a.coord(g,z,p)===a.coord(z,g,p));
      const zero=basis(p).every(t=>!a.coord(g,t,p));
      b.assert(zero===(app.local(g,p)>=0));
      membership++;
    }
    const errors=Array.from({length:h.cols.length},(_,i)=>1n<<BigInt(i));
    flips.push(errors.filter(x=>app.solve(h,x).obs.some(Boolean)).length);
  }
  return {branches,membership,flips};
}

// Input is one pair of decimal integer strings per place. For finite
// approximations the caller must certify both coefficients up to squareclass.
// At infinity a pair with the correct two signs suffices.
function solveValues(certificate,extra,input,entry=12) {
  const {app,b,a}=verifySystem(certificate,entry);
  b.assert(Number.isSafeInteger(extra));
  const h=app.system(extra), values={};
  for(const p of h.P) {
    b.assert(input[p] && input[p].length===2 && input[p].every(s=>typeof s==="string"));
    values[p]=input[p].map(BigInt);
  }
  const target=app.encoding(h.P,values);
  const {obs,four,roots}=app.solve(h,target);
  if(!four) return {target:target.toString(16),obs};
  for(const g of roots) for(const p of h.P)
    b.assert(app.local(a.mul(g,values[p]),p)>=0);
  return {target:target.toString(16),obs,masks:four.map(x=>x.toString(16)),
          constants:roots.map(g=>g.map(String))};
}

module.exports={verifySystem,audit,solveValues};
if(require.main===module) {
  const c=require("./lift12.json");
  if(process.argv.length===2) console.log(audit(c));
  else {
    const {extra,values}=JSON.parse(require("node:fs").readFileSync(process.argv[2],"utf8"));
    console.log(JSON.stringify(solveValues(c,extra,values),null,2));
  }
}
