// Independent product-map test. Only integer coefficients after initial common clearing.
function verify(read,row,report){
"use strict";
function check(x,msg){if(!x)throw Error(msg)}
const d=row===12?828680528299n:288950584484881n;
const [p,r,e]=row===12?[107n,32n,48n]:[103n,30n,32n];
const T=read("theta7_"+row),C=read("dlfour"+row+"_1");
const S=[0,1].flatMap(j=>read("pair9_"+row+"_2_"+j));
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function frac(x){const [a,b="1"]=String(x).split("/");return [BigInt(a),BigInt(b)]}
function common(X){
    const L=X.flat(Infinity).map(a=>frac(a)[1]).reduce((a,b)=>a/gcd(a,b)*b,1n);
    function clear(x){
        if(Array.isArray(x))return x.map(clear);
        const [a,b]=frac(x);return a*(L/b);
    }
    return [L,clear(X)];
}
function seq(n,lo=0){
    if(!n)return [""];
    let a=[];
    for(let i=lo;i<4;i++)for(const t of seq(n-1,i))a.push(i+t);
    return a;
}
const Q=seq(2),W=seq(3);
const sorted=s=>[...s].sort().join("");
const [D,A]=common(S),[h,[q0,q1]]=common(T.q),[l,B]=common(T.transfer);
check(A.length===10&&A.every(c=>c.length===8&&c.every(x=>x.length===4)),"shape");
check(D%p&&h%p&&(r*r-d)%p===0n&&(e*e*h-q0-q1*r)%p===0n,"embedding");
const F=A.map(c=>c.map(([a,b,f,g])=>(a+r*b+e*f+r*e*g)%p));
for(let i=0;i<8;i++){
    const t=F.findIndex((v,j)=>j>=i&&v[i]%p);
    check(t>=0,"rank");[F[t],F[i]]=[F[i],F[t]];
    for(let j=i+1;j<10;j++)F[j]=F[j].map((z,k)=>(z*F[i][i]-F[j][i]*F[i][k])%p);
}
function reduce(rows){
    const piv=[];
    function clear(x){
        for(const [k,v] of piv){
            if(x[k]===0n)continue;
            const s=x[k];
            x=x.map((a,i)=>a*v[k]-s*v[i]);
        }
        return x;
    }
    for(const row of rows){
        const x=clear(row),k=x.findIndex(v=>v!==0n);
        check(k>=0,"relations");
        const g=x.reduce(gcd);
        piv.push([k,x.map(v=>v/g)]);
    }
    return v=>check(clear(v).every(x=>!x),"nonzero remainder");
}
const forms=[C.F,C.G].map(row=>row.map(BigInt));
const test2=reduce(forms);
function times(v,i){
    const out=W.map(()=>0n);
    Q.forEach((m,j)=>out[W.indexOf(sorted(i+m))]+=v[j]);
    return out;
}
const test3=reduce(forms.flatMap(v=>[0,1,2,3].map(i=>times(v,i))));
function product([a,b,c,f],[u,v,s,t]){
    const g=c*s+d*f*t,j=c*t+f*s;
    return [h*(a*u+d*b*v)+q0*g+d*q1*j,
        h*(a*v+b*u)+q0*j+q1*g,
        h*(a*s+c*u+d*(b*t+f*v)),h*(b*s+c*v+a*t+f*u)];
}
const plus=(x,y)=>x.map((a,i)=>a+y[i]);
function transfer(v,i,j){
    const [a,b,c,f]=v;
    return B[Q.indexOf(sorted(String(i)+j))].map(([u,w])=>
        [2n*(a*u+d*b*w),2n*(b*u+a*w),2n*(c*u+d*f*w),2n*(f*u+c*w)]);
}
function relation(i,j,k,m){
    const even=Q.map(()=>[0n,0n,0n,0n]),odd=W.map(()=>[0n,0n,0n,0n]);
    for(let s=0;s<8;s++)for(let t=0;t<8;t++){
        const a=product(A[i][s],A[j][t]),b=product(A[k][s],A[m][t]);
        const v=a.map((x,z)=>x-b[z]);
        if(s>=4&&t>=4){
            const idx=Q.indexOf(sorted(String(s-4)+(t-4)));
            even[idx]=plus(even[idx],v.map(x=>l*x));
        }else if(s<4&&t<4){
            transfer(v,s,t).forEach((y,z)=>even[z]=plus(even[z],y));
        }else{
            const x=Math.max(s,t)-4;
            transfer(v,0,Math.min(s,t)).forEach((y,z)=>{
                const idx=W.indexOf(sorted(x+Q[z]));
                odd[idx]=plus(odd[idx],y);
            });
        }
    }
    for(let b=0;b<4;b++){
        test2(even.map(x=>x[b]));
        test3(odd.map(x=>x[b]));
    }
}
// Use the three pairings of each sorted quadruple, removing duplicates.
let count=0;
for(const [a,b,c,g] of seq(4)){
    const idx=(u,v)=>Q.indexOf(u+v);
    const seen=new Set();
    for(const [i,j] of [[idx(a,b),idx(c,g)],[idx(a,c),idx(b,g)],[idx(a,g),idx(b,c)]]){
        const tag=[i,j].sort().join(",");
        if(seen.has(tag))continue;
        if(seen.size){relation(i,j,idx(a,b),idx(c,g));count++}
        seen.add(tag);
    }
}
check(count===20,"count");
report({row,rank:8,relations:count});
}
const fs=require("node:fs");
function source(n){
    const raw=fs.readFileSync(n+".json","utf8");
    // Quote integer tokens outside strings to preserve every digit.
    return JSON.parse(raw.replace(/"(?:[^"\\]|\\.)*"|-?\d+/g,
        s=>s.startsWith('"')?s:'"'+s+'"'));
}
for(const i of [12,16])verify(source,i,console.log);
