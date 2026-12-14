// Exact integer lower bounds for the clock process. No packages or input files.
"use strict";
(function () {
const say=typeof text==="function"?text:s=>console.log(s);
function check(b){if(!b)throw new Error("Failed exact check");}
const N=20000, n=BigInt(N), Q=10n**15n, cuts=[0,10000,7615,6659,6057,5624].map(v=>2*v);
const round=(a,b,up)=>up?(a+b-1n)/b:a/b;
const zero=()=>Array(N+1).fill(0n);
function clocks(d) {
    let p=zero();
    for(let i=1;i<=cuts[d];i++){
        let j=BigInt(i-1);
        p[i]=Q*(n*n)**BigInt(d-1)/(n*(n*n-j*j)**BigInt(d-1));
    }
    check(p.reduce((a,b)=>a+b,0n)<=Q);
    return p;
}
const P=[null,...[1,2,3,4,5].map(clocks)];
// Signal laws and reception probabilities. Each number is scaled by Q.
// When u=null, a directed signal just takes the earlier of its two clocks.
function update(d,u,up,root=false,regular=false){
    let a=zero(),s=0n;
    let cut=regular?N:cuts[d], p=regular?P[1]:P[d];
    let power=root?d:d-1,den=Q**BigInt(2*power);
    for(let i=1;i<=N;i++){
        if(i<=cut) {
            s+=u===null?p[i]:round(p[i]*(Q*Q-u[i]*u[i])**BigInt(power),den,up);
            if(s>Q)s=Q;
        }
        a[i]=i<=cut||root?s:
           round(Q*BigInt(i-cut)+s*BigInt(N-i),BigInt(N-cut),up);
        check(a[i]>=a[i-1]&&a[i]<=Q);
    }
    return a;
}
function run(degrees,r,A,B,C,regular=false){
    let u=null;
    for(let k=0;k<=r;k++){
        let up=k%2===0;
        let v=zero().fill(up?0n:Q);
        for(let d of degrees){
            let w=update(d,u,up,false,regular);
            for(let i=0;i<=N;i++) if(up?w[i]>v[i]:w[i]<v[i]) v[i]=w[i];
        }
        u=v;
    }
    let bounds=degrees.map(d=>update(d,u,false,true,regular)[N]);
    say("g >= "+(2*r+2)+"  d = "+degrees.join(",")+"  lower numerators / 10^15 = "+bounds.join(","));
    for(let j=0;j<degrees.length;j++)
        check(3n*BigInt(C)*bounds[j]>=BigInt(3*A-B*degrees[j])*Q);
    if(!regular){
        check(A<=C&&A<=(Math.max(...degrees)+1)*B);
    }
}
run([3],2,139,0,250,true);
run([1,2,3,4],4,45,9,64);
run([1,2,3,4,5],6,700,133,1000);
say("CLOCK CHECKS PASSED");
})();
