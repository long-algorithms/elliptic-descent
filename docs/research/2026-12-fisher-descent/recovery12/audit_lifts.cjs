// Independent local enumeration and elimination of the residual-prime rows.
"use strict";
const {verifySystem}=require("./lift12.cjs");

function exhaustive(cert,entry){
  const {b,a,m,app}=verifySystem(cert,entry);
  const {assert,D,label,hil,mod,rad,inv,val}=b;
  const {mul,coord,square,norm}=a;
  let reps=0, splitChecks=0, reciprocity=0;
  const seen=new Set();
  for(const {extra} of cert.systems){
    const h=app.system(extra);
    for(let i=0;i<h.G.length;i++) for(let j=0;j<=i;j++){
      const g=h.G[i], k=h.G[j];
      assert(!h.P.reduce((s,p)=>s^coord(g,k,p),0),"global reciprocity");
      reciprocity++;
    }
    for(const p of h.P){
      if(seen.has(p))continue;
      seen.add(p);
      const basis=h.rows.filter(r=>r[0]===p).map(r=>r[1]);
      const size=1<<(2*basis.length);
      const group=[[1n,0n]];
      function* candidates(){
        yield* h.G;
        yield* basis;
        for(let i=-32n;i<=32n;i++){
          yield [i,1n];
          if(p)yield [1n,p*i];
        }
      }
      for(const g of candidates()){
        if(group.some(k=>square(mul(g,k),p)))continue;
        group.push(...group.map(k=>mul(k,g)));
        if(group.length===size)break;
      }
      assert(group.length===size,"local spanning set "+p);
      const counts=new Map();
      for(const g of group){
        const mask=basis.reduceRight((s,k)=>2*s+coord(g,k,p),0);
        counts.set(mask,1+(counts.get(mask)||0));
        assert((app.local(g,p)>=0)===(mask===0),"local quotient");
        reps++;
      }
      assert(counts.size===1<<basis.length);
      assert([...counts.values()].every(v=>v===counts.size));
      if(label(D,p))continue;
      // Compare via both embeddings at every split place, including 2.
      let r=0n;
      if(p){
        const bound=6+Math.max(...[...group,...basis].map(g=>val(norm(g),p)));
        if(p===2n){
          r=1n;
          for(let k=3;k<=bound;k++){
            if(((r*r-D)>>BigInt(k))&1n)r+=1n<<BigInt(k-1);
          }
        }else{
          r=rad(D,p);
          const invDeriv=inv(2n*r,p);
          for(let k=1,q=p;k<bound;k++,q*=p)r+=mod(((D-r*r)/q)*invDeriv,p)*q;
        }
        assert(val(r*r-D,p)>=bound);
      }
      function components([x,y]){
        if(p)return [x+r*y,x-r*y];
        if(x*x>D*y*y)return [x,x];
        return [y,-y];
      }
      for(const g of group)for(const k of basis){
        const [u,v]=components(g), [w,z]=components(k);
        assert(coord(g,k,p)===(hil(u,z,p)^hil(v,w,p)),"split comparison");
        splitChecks++;
      }
    }
  }
  return {reps,splitChecks,reciprocity};
}

function residual(cert){
  const {b,a,app}=verifySystem(cert,12);
  const {assert,D,val,mod,label}=b;
  const base=app.system(0);
  const out=[];
  // Signs of normalized a at q, and scalar correction on S in SIGN12.
  const observations=[[25793,-1,1],[1780201,1,-1],[51721,1,-1],[17669,-1,1]];
  for(const [extra,sign,correction] of observations){
    assert(sign*correction===-1);
    const p=BigInt(extra), h=app.system(extra), g=h.G.at(-1);
    const [x,y]=g, k=mod(-x*b.inv(y,p),p);
    assert(val(a.norm(g),p)===1&&mod(k*k-D,p)===0n);
    assert(h.G[14][0]===p&&h.G[14][1]===0n);
    const idx=[...Array(26).keys()].filter(i=>i!==14&&i!==25);
    assert(idx.every((i,j)=>h.cols[i]===base.cols[j]));
    const tail=[h.cols[14]>>24n,h.cols[25]>>24n];
    assert(!b.kernel(tail).length);
    const options=[];
    for(const root of [k,p-k]){
      const u=818677172n+7654n*root;
      assert(u%p);
      const factor=label(u,p)?-1:1;
      // For the opposite root, multiplying by p interchanges the parities.
      const column=h.cols[25]^(root===k?0n:h.cols[14]);
      const prefix=column&0xffffffn;
      const bit=s=>s?s&1n^bit(s>>1n):0n;
      assert((-1)**Number(bit((column&0x3000000n)&h.left[2]))===factor);
      assert((-1)**Number(bit(prefix&base.left[2]))===factor);
      if(sign===factor)options.push({root:Number(root),timesPrime:root!==k,
        tail:Number(column>>24n),offset:prefix.toString(16).padStart(6,"0")});
    }
    assert(options.length);
    out.push({extra,options});
  }
  return out;
}
module.exports={exhaustive,residual};
if(require.main===module){
  const c=require("./lift12.json");
  console.log(JSON.stringify({row12:exhaustive(c,12),
    row16:exhaustive(require("./lift16.json"),16),residual:residual(c)},null,2));
}
