// Alternate computation for v25. Uniform precision of 10^21.
// Keep the whole running sum at its exact common denominator before rounding.
// No external data, packages or network calls.
"use strict";
(function(){
const put=typeof text==="function"?text:m=>console.log(m);
function requireThat(v,msg){if(!v)throw new Error(msg||"assertion");}
const N=20000n,L=10n**21n,P=10n**15n;
const stop=[0,20000,15230,13318,12114,11248];
function scenario(top,depth,regular,expected){
    const types=regular?[3]:Array.from({length:top},(_,i)=>i+1);
    const limits=types.map(d=>regular?20000:stop[d]);
    const pmf=types.map((d,j)=>{
        let v=Array(limits[j]+1).fill(0n),w=0n;
        for(let i=1;i<v.length;i++){
            let r=BigInt(i-1), num=P,den=N;
            if(!regular)for(let k=1;k<d;k++){num*=N*N;den*=(N-r)*(N+r);}
            v[i]=num/den; w+=v[i];
        }
        requireThat(w<=P);return v;
    });
    let old=null;
    for(let h=0;h<=depth+1;h++){
        let final=h===depth+1;
        let upper=h%2===0;
        let S=types.map(()=>0n), q=types.map(d=>h===0?0:final?d:d-1);
        let denom=q.map(k=>P*L**BigInt(2*k));
        let next=[0n];
        for(let i=1;i<=20000;i++){
            let base=h===0?1n:(L-old[i])*(L+old[i]);
            let best=upper?0n:L;
            for(let j=0;j<types.length;j++){
                if(i<=limits[j]) S[j]+=pmf[j][i]*base**BigInt(q[j]);
                let a=S[j], b=denom[j];
                if(!final&&i>limits[j]){
                    a=a*BigInt(20000-i)+b*BigInt(i-limits[j]);
                    b=b*BigInt(20000-limits[j]);
                }
                requireThat(a>=0n&&a<=b);
                let value=(L*a+(upper?b-1n:0n))/b;
                if(upper?value>best:value<best)best=value;
                if(final&&i===20000){
                    requireThat(value>=BigInt(expected[j])*(L/P),"comparison to primary certificate");
                    put("depth "+depth+" degree "+types[j]+" certified / 10^21 = "+value);
                }
            }
            next.push(best);
        }
        old=next;
    }
}
scenario(3,2,true,["556017676688049"]);
scenario(4,4,false,["661826919654184","610088098381304","565178759832045","530570315136619"]);
scenario(5,6,false,["665728508234120","613514853256194","567055440848243","531419112463266","502987551793624"]);
// Terminal type arithmetic. k vertices of a simple graph, l missing incidences.
let negatives=[];
for(let k=1;k<18;k+=2)for(let l=1;l<=3*k;l+=2){
    if(3*k-l>k*(k-1)||k+3*l>=18)continue;
    negatives.push([k,l,18-k-3*l].join(","));
}
requireThat(negatives.join("|")==="1,3,8|3,3,6|5,1,10|5,3,4|7,1,8|7,3,2|9,1,6|11,1,4|13,1,2");
let points=[44,13,22,26,0,75,30,120], edge=[],counts=Array(8).fill(0);
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){
    let k=points.indexOf((points[i]+points[j])/2);
    if(k>=0){let e=[i,j,k];edge.push(e);for(let v of e)counts[v]++;}
    for(let u=j+1;u<8;u++)for(let v=u+1;v<8;v++){
        let A=[points[i],points[j],points[u],points[v]],S=new Set();
        for(let a of A)for(let b of A)if(a>b)S.add(a-b);
        requireThat(S.size>=5);
    }
}
requireThat(counts.sort().join()==="1,2,2,2,2,2,2,2"&&edge.length===5);
function tau(H) {
    let ans=8;
    for(let mask=0;mask<256;mask++){
        if(H.every(e=>e.some(i=>mask>>i&1)))
            ans=Math.min(ans,mask.toString(2).split("1").length-1);
    }
    return ans;
}
requireThat(tau(edge)===3&&edge.every(e=>tau(edge.filter(z=>e!==z))===2));
put("V25 ALTERNATE CHECKS PASSED");
})();
