// Run from this directory with Node.js. Read only the published arithmetic inputs.
function audit(read,report){
"use strict";
function check(x,msg="identity"){if(!x)throw Error(msg)}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function norm(a,b=1n){
    check(b!==0n);
    const g=gcd(a,b)*(b>0n?1n:-1n);
    return [a/g,b/g];
}
function frac(a){return Array.isArray(a)?a:norm(...String(a).split("/").map(BigInt))}
function add(a,b){let [c,d]=frac(a),[e,f]=frac(b);return norm(c*f+d*e,d*f)}
function mul(a,b){let [c,d]=frac(a),[e,f]=frac(b);return norm(c*e,d*f)}
function sub(a,b){return add(a,mul(-1,b))}
function sq(a){return mul(a,a)}
function val(a,p){
    if(!a)return Infinity;
    let k=0;
    while(a%p===0n){k++;a/=p}
    return k;
}
function ord(a,p){let [x,y]=frac(a);return val(x,p)-val(y,p)}
function mod(a,p){return (a%p+p)%p}
function pow(a,b,p){
    let h=1n;
    for(;b;b>>=1n,a=a*a%p)if(b&1n)h=h*a%p;
    return mod(h,p);
}
function hilbert(x,y,p){
    const a=x[0]*x[1],b=y[0]*y[1];
    check(a&&b);
    if(!p)return a<0n&&b<0n?-1:1;
    const i=BigInt(val(a,p)),j=BigInt(val(b,p)),u=a/p**i,v=b/p**j;
    if(p===2n){
        const k=(u-1n)*(v-1n)/4n+i*(v*v-1n)/8n+j*(u*u-1n)/8n;
        return (k&1n)?-1:1;
    }
    const h=(p-1n)/2n;
    const w=mod((i*j*h&1n?-1n:1n)*pow(u,j*h,p)*pow(v,i*h,p),p);
    check(w===1n||w===p-1n);
    return w===1n?1:-1;
}
function monomials(X,n,i=0){
    if(n===0)return [1n];
    let r=[];
    for(let j=i;j<4;j++)for(const y of monomials(X,n-1,j))r.push(X[j]*y);
    return r;
}
function prepare(data,d){
    const [a,b]=data.norm.map(BigInt);
    const pol=data.sections.map(row=>row.map(([x,y])=>[
        add(mul(a,x),mul(d*b,y)),add(mul(b,x),mul(a,y))
    ]));
    return [0,1].map(h=>pol.map(row=>{
        const l=row.reduce((l,z)=>l/gcd(l,z[h][1])*z[h][1],1n);
        return [l,row.map(z=>l/z[h][1]*z[h][0])];
    }));
}
function evaluate(forms,pt){
    const X=pt.X.map(BigInt),w=pt.w.map(BigInt),v=pt.v.map(BigInt);
    const weights=[mul(w,v),v,w,1];
    return forms.map(rows=>rows.map(([l,c],i)=>{
        const z=monomials(X,i+1);
        check(z.length===c.length);
        return mul(weights[i],norm(c.reduce((s,t,k)=>s+t*z[k],0n),l));
    }).reduce(add));
}
function signs(d,n,c,e,eta,S){
    // First argument -1/rho = -n*r/d. Second argument c+e*r.
    const lambda=norm(n*c,d*e),N=norm(-n*n,d),t=norm(1n,c);
    const out=[];
    for(const p of [0n,...S]){
        const h=hilbert(lambda,frac(eta),p)*hilbert(N,t,p);
        if(h<0)out.push(String(p));
    }
    check(!(out.length%2));
    return out;
}
function sqrtq(a){
    return a.map(x=>{
        check(x>0n,"positive rational expected");
        let y=1n<<BigInt(Math.ceil(x.toString(2).length/2));
        while(y*y>x)y=(y+x/y)/2n;
        check(y*y===x,"rational square expected");
        return y;
    });
}
function checkTrace(row,d,content,scales){
    const w=read("trace_"+row);
    const k=row===12?-42697082055n:14595n;
    const [a,b]=w.beta,m=sqrtq(sub(sq(a),mul(d,sq(b))));
    check(w.sign==="1"&&w.coeff.length===8);
    for(const s of scales){
        const z=w.scales[s], [x,y]=z.lam;
        check(z.orientation==="1");
        check(sub(sub(sq(x),mul(k,sq(y))),z.norm)[0]===0n,"norm");
        sqrtq(mul(norm(2n*content*s,BigInt(z.norm)),add(a,m)));
    }
}
for(const row of [12,16]){
    const doc=read("adic8_"+row),d=BigInt(doc.K);
    const [x,y]=doc.classes.map(BigInt),g=gcd(x,y),n=-x/g;
    check(n*(-y/g)===d&&n*n*y===d*x);
    checkTrace(row,d,BigInt(doc.d),[x,y]);
    const S=Object.keys(doc.finite).map(BigInt);
    let k=d*n;
    for(const p of S)while(k%p===0n)k/=p;
    check(k===1n);
    const [c,e,eta]=row===12?[818677172n,7654n,-6571815n]:
        [563838205569626603n,11277025958n,26093989n];
    const forms=prepare(read("theta7_"+row),d);
    let count=0,min=Infinity;
    for(const p of S){
        const pt=doc.finite[p], [U,J]=evaluate(forms,pt);
        const [A,B]=[x,y].map(t=>pt.branches[t].flatMap(
            ({R,z})=>z.map(h=>[R.map(BigInt),h.map(BigInt)])));
        check(A.length===B.length&&A.length>0);
        const used=new Set();
        for(const [R,z] of A){
            const r=ord(sub(sq(R),sub(sq(U),mul(d,sq(J)))),p);
            check(r>=64,"R "+row+" "+p+" "+r);
            const left=mul(mul(n,J),z);
            check(left[0]&&add(U,R)[0]);
            const prec=B.map(([H,t])=>{
                const right=mul(add(U,R),t);
                return Math.min(ord(add(R,H),p)-ord(R,p),
                    ord(sub(left,right),p)-ord(left,p));
            });
            const indices=prec.map((a,i)=>a>=64?i:-1).filter(i=>i>=0);
            check(indices.length===1&&!used.has(indices[0]),"branch "+p+" "+prec);
            used.add(indices[0]);count++;min=Math.min(min,prec[indices[0]]);
        }
    }
    report({row,n:String(n),count,min,minus:signs(d,n,c,e,eta,S)});
}
}

const fs=require("node:fs");
function source(n){
    const raw=fs.readFileSync(n+".json","utf8");
    // Quote integer tokens outside strings to preserve every digit.
    return JSON.parse(raw.replace(/"(?:[^"\\]|\\.)*"|-?\d+/g,
        s=>s.startsWith('"')?s:'"'+s+'"'));
}
audit(source,console.log);
