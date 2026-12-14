// Erdős 757 v24.  Standalone ECMAScript 2020.  No packages, no file or network access.
// The simplex is just a witness generator. Every answer is checked using BigInt.
// The finite normal fan, partition list and nine-row tables are rebuilt from scratch.
"use strict";
(function () {
const log = typeof text === "function" ? text : s => console.log(s);
function check(q, why="check failed") { if (!q) throw new Error(why); }
const seq = n => Array.from({length:n}, (_,i)=>i);
const bit = (s,i) => (s>>i)&1;
const sum = a => a.reduce((x,y)=>x+y,0);
const dot = (a,b) => sum(a.map((x,i)=>x*b[i]));
const pop = s => {let k=0; for(;s;s&=s-1) ++k; return k;};
const labels="abcdef", S=seq(32), pos=seq(5), vec=S.map(s=>pos.map(i=>bit(s,i)));
const patterns={D:"-abcde",R:"-abcbd",F:"abcdef",J:"abcbde"};
// List every inclusion-minimal new cover given the old state.
function local(t) {
    const edges=[[-1,28]];
    for(let j=0;j<6;j++) if(t[j]!=="-")
        edges.push([labels.indexOf(t[j]),(1<<Math.floor(j/3))|(4<<(j%3))]);
    const k=1+Math.max(...edges.map(e=>e[0]));
    const states=seq(1<<k);
    const offers=states.map(s=>{
        let ok=S.filter(q=>edges.every(([i,h])=>(q&h)||(i>=0&&bit(s,i))));
        return ok.filter(q=>!ok.some(z=>z!==q&&(q&z)===z));
    });
    function cost(w) {
        let c=vec.map(x=>dot(x,w));
        return offers.map(L=>Math.min(...L.map(q=>c[q])));
    }
    return {k,states,edges,offers,cost,g:cost([1,1,1,1,1])};
}
function det3(a,b,c,i,j,k) {
    return a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])+a[k]*(b[i]*c[j]-b[j]*c[i]);
}
function normal(a,b,c,d) {
    function minor(i,j,k,l) {
        return a[i]*det3(b,c,d,j,k,l)-a[j]*det3(b,c,d,i,k,l)
             +a[k]*det3(b,c,d,i,j,l)-a[l]*det3(b,c,d,i,j,k);
    }
    return [minor(1,2,3,4),-minor(0,2,3,4),minor(0,1,3,4),-minor(0,1,2,4),minor(0,1,2,3)];
}
const gcd = (a,b)=>b?gcd(b,a%b):Math.abs(a);
const diff = (x,y)=>pos.map(i=>bit(x,i)-bit(y,i));
function rankFour(rows) {
    // Four elimination steps at most. Entry sizes before step 4 are <=128.
    let pivots=[];
    for(let v of rows){
        for(let [j,u] of pivots)
            if(v[j]) v=v.map((a,k)=>u[j]*a-v[j]*u[k]);
        let j=v.findIndex(a=>a!==0);
        if(j>=0) pivots.push([j,v]);
        if(pivots.length===4) return true;
    }
    return false;
}
function fan(H) {
    const units=pos.map(i=>vec[1<<i]);
    const index=new Map(units.map(v=>[v.join(),v]));
    for(let L of H.offers) for(let a of L) for(let b of L) if(a<b) {
        let v=diff(a,b); index.set(v.join(),v);
    }
    const V=[...index.values()], candidates=new Map(), rays=new Map();
    for(let i=0;i<V.length;i++) for(let j=0;j<i;j++)
    for(let k=0;k<j;k++) for(let l=0;l<k;l++) {
        let w=normal(V[i],V[j],V[k],V[l]);
        let lo=Math.min(...w),hi=Math.max(...w);
        if((lo<0&&hi>0)||(!lo&&!hi)) continue;
        let div=w.reduce(gcd,0)*(lo<0?-1:1);
        w=w.map(x=>x/div);
        candidates.set(w.join(),w);
    }
    for(let w of candidates.values()) {
        let rows=units.filter((v,i)=>!w[i]), values=vec.map(v=>dot(v,w)), f=H.cost(w);
        H.offers.forEach((L,i)=>{
            let K=L.filter(x=>values[x]===f[i]);
            for(let z of K.slice(1)) rows.push(diff(K[0],z));
        });
        if(rankFour(rows)){
            check(w.every(x=>Number.isInteger(x)&&x>=0&&x<=9),"weight encoding");
            rays.set(w.join(""),f);
        }
    }
    return [V.length,candidates.size,rays];
}
// LP in old masses p>=0 with A p <= b.  All right sides and costs are integers.
function base(k,pairs=false) {
    let A=[], b=[], V=seq(1<<k);
    function eq(row,y){A.push(row,row.map(x=>-x));b.push(y,-y);}
    eq(V.map(()=>1),9);
    for(let i=0;i<k;i++) eq(V.map(s=>bit(s,i)),4);
    if(pairs) for(let i=0;i<k;i++) for(let j=0;j<i;j++) {
        let row=V.map(s=>bit(s,i)*bit(s,j));
        A.push(row,row.map(x=>-x));b.push(3,-1);
    }
    return {A,b};
}
let certificates=0;
function certify(A,b,c,x,y,D,M) {
    // x / D is primal, y / D is dual. No trust in the pivot choices is needed.
    check([D,M,...x,...y,...c,...b].every(z=>Number.isSafeInteger(z)));
    check(D>0&&x.every(z=>z>=0)&&y.every(z=>z>=0));
    const X=x.map(BigInt), Y=y.map(BigInt), d=BigInt(D), m=BigInt(M);
    let col=Array(c.length).fill(0n), q=0n, r=0n;
    for(let i=0;i<A.length;i++){
        let s=0n; r+=Y[i]*BigInt(b[i]);
        for(let j=0;j<c.length;j++) if(A[i][j]){
            let a=BigInt(A[i][j]); s+=X[j]*a; col[j]+=Y[i]*a;
        }
        check(s<=d*BigInt(b[i]),"primal");
    }
    for(let j=0;j<c.length;j++){
        check(col[j]>=d*BigInt(c[j]),"dual"); q+=X[j]*BigInt(c[j]);
    }
    check(q===m&&r===m,"duality");
    certificates++;
}
function lp({A,b},c) {
    const m=b.length,n=c.length, art=n+m, B=seq(m).map(i=>n+i), N=seq(n).concat(art);
    const T=A.map((r,i)=>r.concat(-1,b[i]));
    T.push(c.map(x=>-x).concat(0,0),Array(n).fill(0).concat(1,0));
    let D=1,steps=0;
    function pivot(i,j){
        let v=T[i][j],sg=v>0?1:-1;
        for(let l=0;l<m+2;l++)if(l!==i){
            let x=T[l][j];
            for(let k=0;k<n+2;k++)if(k!==j){
                let t=(T[l][k]*v-x*T[i][k])*sg/D;
                check(Number.isSafeInteger(t)&&Math.abs(t)<=60000000,"pivot range");
                T[l][k]=t;
            }
            T[l][j]=-x*sg;
        }
        for(let k=0;k<n+2;k++) T[i][k]=(k===j?D:T[i][k])*sg;
        D=Math.abs(v); [B[i],N[j]]=[N[j],B[i]];
        check(++steps<=2000,"pivot limit");
    }
    function phase(o){
        for(;;){
            let j=-1;
            for(let k=0;k<=n;k++)if(N[k]!==art&&T[o][k]<0&&
              (j<0||(steps<200&&T[o][k]<T[o][j])||((T[o][k]===T[o][j]||steps>=200)&&N[k]<N[j]))) j=k;
            if(j<0) return;
            let i=-1;
            for(let l=0;l<m;l++)if(T[l][j]>0){
                let delta=i<0?-1:T[l][n+1]*T[i][j]-T[i][n+1]*T[l][j];
                if(delta<0||(delta===0&&B[l]<B[i])) i=l;
            }
            check(i>=0,"unbounded");pivot(i,j);
        }
    }
    let i=b.indexOf(Math.min(...b));
    if(b[i]<0){
        pivot(i,n);phase(m+1);check(T[m+1][n+1]===0,"infeasible");
        i=B.indexOf(art);
        if(i>=0){let j=T[i].findIndex((v,k)=>v!==0&&k<=n); if(j>=0)pivot(i,j);}
    }
    phase(m);
    let x=Array(n).fill(0),y=Array(m).fill(0),M=T[m][n+1];
    B.forEach((u,i)=>{if(u<n)x[u]=T[i][n+1];});
    N.forEach((u,j)=>{if(u>=n&&u<art)y[u-n]=T[m][j];});
    certify(A,b,c,x,y,D,M);
    return {D,M,x};
}

// Each listed inequality is essential even with all the others present.
const weights={
 D:"11111 11011 01111 23122 23232 12223 23223 12232",
 R:"11111 11011 01111 23232 12223 23223 12232",
 F:"10111 11111 11011 11101 11110 01111 12111 12112 11112 12122 12212 12223 22112 12221 12121 11121 12232 22121 11211 12211 12322 22211 23122 23324 23342 21122 32234 32243 11222 13222 24323 24332 23322 23212 23234 23432 21232 21212 32324 32423 21322 33422 23232 24233 33242 21112 21111 32212 32122 31222 32223 42233 42323 33224 23221 23243 23423 21223 23223 21221 32432 32342 21121 32221 32232 42332 21211 32322",
 J:"10111 11111 11011 11101 11110 01111 12112 12122 11121 12232 12221 12121 22121 11211 12211 12322 13222 24332 23322 22211 21232 23432 21112 21212 21322 32423 33422 23232 33242 23243 21121 21221 32342 31222 32232 42332 21211 32322"
};
const bound = z=>4*sum([...z].map(Number));
function testFan(name,H){
    let [planes,raw,rays]=fan(H);
    const known={D:[50,1630,108,8],R:[41,899,66,7],F:[65,4427,359,68],J:[57,3052,180,38]};
    H.tests=weights[name].split(" ");
    check(new Set(H.tests).size===H.tests.length&&H.tests.every(s=>rays.has(s)));
    check([planes,raw,rays.size,H.tests.length].join()===known[name].join());
    const unrestricted=base(H.k);
    function except(z){
        let B=base(H.k);
        for(let s of H.tests)if(s!==z){B.A.push(rays.get(s));B.b.push(bound(s));}
        return B;
    }
    let byOthers=0;
    for(let [s,f] of rays){
        let listed=H.tests.includes(s),B=listed?except(s):unrestricted;
        let {M,D}=lp(B,f);
        if(listed){check(M>D*bound(s),"redundant "+s);continue;}
        if(M>D*bound(s)){
            ({M,D}=lp(except(null),f));check(M<=D*bound(s),"missing "+s);byOthers++;
        }
    }
    H.f=rays;
    log(name+"  planes / normals / rays / tests = "+known[name].join(" / ")+"  by other tests = "+byOthers);
}
// Independent groups of marks.  No restrictions on within-group correlation.
function partitions(n){
    let P=[[]];
    for(let i=0;i<n;i++){
        let Q=[];
        for(let G of P){
            Q.push(G.concat([[i]]));
            for(let j=0;j<G.length;j++){let F=G.slice();F[j]=F[j].concat(i);Q.push(F);}
        }
        P=Q;
    }
    return P;
}
const refines=(G,F)=>G.every(J=>F.some(K=>J.every(i=>K.includes(i))));
const code=G=>G.map(J=>J.map(i=>labels[i]).join("")).join("|");
// For a positive result, all but the largest group have size <= 2.
// The three-point list is used ONLY to produce negative witnesses.
const W3=[[1,0,0,4,4,0,0,0],[0,1,1,3,4,0,0,0],[1,4,0,0,0,0,4,0],
[0,1,4,0,1,3,0,0],[1,0,4,0,0,4,0,0],[0,4,1,0,1,0,3,0],
[3,0,0,2,0,2,2,0],[5,0,0,0,0,0,0,4],[0,5,5,0,5,0,0,3]];
function groupTest(H,P,restrict=false){
    let G=P.slice().sort((a,b)=>b.length-a.length), k=G[0].length;
    let I=G.map(g=>seq(1<<g.length).map(s=>sum(g.map((j,i)=>bit(s,i)<<j))));
    let L=base(k,restrict), T=[[[0,1]]], norm=1;
    for(let i=1;i<G.length;i++){
        let r=G[i].length;
        let V=r===1?[[5,4]]:r===2?(restrict?[[2,3,3,1],[4,1,1,3]]:[[1,4,4,0],[5,0,0,4]]):W3;
        check(r<=3&&(!restrict||r<=2));
        let U=[];
        for(let g of V){
            let a=g.map(y=>18*y/sum(g));
            check(a.every(y=>Number.isSafeInteger(y)&&y>=0)&&sum(a)===18);
            for(let j=0;j<r;j++)check(sum(a.map((z,q)=>bit(q,j)*z))===8);
            for(let row of T)U.push(row.flatMap(([x,y])=>a.map((z,j)=>[x+I[i][j],y*z]).filter(q=>q[1])));
        }
        T=U;norm*=18;
    }
    let tests=restrict?["11111"]:["11111",...H.tests.filter(s=>s!=="11111")];
    let tight=false;
    for(let s of tests)for(let row of T){
        let f=H.f.get(s),c=I[0].map(x=>sum(row.map(([y,z])=>z*f[x+y])));
        let div=c.reduce(gcd,0)||1;
        let {D,M}=lp(L,c.map(v=>v/div));
        let top=restrict?(H.k===4?346:349):18*bound(s);
        let gap=18n*BigInt(M)*BigInt(div)-BigInt(top)*BigInt(norm)*BigInt(D);
        if(gap>0n){check(!restrict,"split bound");return {fail:s};}
        if(!gap)tight=true;
    }
    check(G.slice(1).every(g=>g.length<=2),"incomplete positive proof");
    return {tight};
}
function testGroups(name,H){
    let P=partitions(H.k),good=[],bad=[],tight=false;
    for(let G of P){
        let {fail}=groupTest(H,G);(fail?bad:good).push(G);
        if(G.length===2&&(name==="R"||name==="D")){
            let z=groupTest(H,G,true);tight=tight||z.tight;
        }
    }
    if(name==="R"||name==="D") check(tight);
    let tops=good.filter(G=>!good.some(F=>G!==F&&refines(G,F)));
    let expect={D:["acd|be","ace|bd","ad|bce","ae|bcd","ab|ce|d","ab|cd|e","abc|de"],
        R:["acd|b","ad|bc"],F:["a|b|c|df|e","a|b|c|d|ef","a|b|c|de|f","ac|b|d|e|f","a|bc|d|e|f","ab|c|d|e|f"],J:[]};
    check(tops.map(code).sort().join()===expect[name].sort().join(),"partition list");
    check(good.length==={D:36,R:7,J:0,F:7}[name]);
    check(bad.every(G=>tops.every(F=>!refines(G,F))));
    log(name+"  independent groups = "+good.length+" / "+P.length+"   "+tops.map(code).join("  "));
}
// Pair-sum collisions, with capital O denoting slope zero. Ordered
// strings for the middles accompany edges in the same order as the paper.
function collisions(names,X,edges,middle){
    let table=new Map(),expected=[];
    check(new Set(X).size===X.length);
    let pair=(a,b)=>[a,b].sort().join("");
    for(let i=0;i<X.length;i++)for(let j=0;j<=i;j++){
        let z=X[i]+X[j];
        if(!table.has(z))table.set(z,[]);
        table.get(z).push(pair(names[i],names[j]));
    }
    edges.forEach((e,i)=>{
        let v=middle[i],q=e.replace(v,"");check(q.length===2);
        expected.push([v+v,pair(q[0],q[1])].sort().join("="));
    });
    let actual=[...table.values()].filter(L=>L.length>1).map(L=>L.sort().join("="));
    check(expected.sort().join()===actual.sort().join(),"coordinate check");
}
function examples(){
    collisions("abcdexyuvw",[0,143,1,3,455,20,77,153,40,266],
        ["axv","bxw","cyu","dyv","eyw","uvw"],"xbyvwu");
    collisions("abcdxyuvw",[0,15,51,3,7,13,32,14,23],
        ["axv","bxw","cyu","byv","dyw","uvw"],"xbuvyw");
    collisions("Obexyuvw",[0,15,48,2,8,16,4,28],
        ["Oxv","bxw","Oyu","Oyv","eyw","uvw"],"xbyvwu");
    collisions("Obcxyuvw",[0,9,33,4,7,20,8,14],
        ["Oxv","bxw","cyu","byv","Oyw","uvw"],"xbuvyw");
}
examples();

function smallFacts(H,R) {
    for(let s of H.states) {
        let [a,b,c,d,e]=pos.map(i=>bit(s,i));
        const f=z=>H.f.get(z)[s];
        check(f("11111")===2+Number(!(a||b||c||d*e))-Number(!!(a*c*d||b*c*e||a*b*d*e)));
        check(f("01111")===2-Number(c+d+e>=2));
        check(f("11011")<=2-a*d-b*e);
        check(f("23122")<=5-c-2*a*d-b*e);
        check(f("12223")<=5-b-d*e);
        check(f("12232")<=5-a-d*e);
        check(f("23232")<=7-a-2*c-d+a*c-a*d-b*e);
        check(f("23223")<=7-b-2*c-e+b*c-a*d-b*e);
        let k=a+2*b+4*c+8*e;
        if(d===b){
            check(R.g[k]===H.g[s]);
            check(R.g[k]<=3-a-c+a*c-b*e);
            check(2*R.g[k]<=6-a-b-c-b*e);
        }
    }
    let P=[6,7,8,8,14,16,19,21,25];
    check(sum(P.map(s=>H.g[s]))===21);
    for(let i of pos) {
        check(sum(P.map(s=>bit(s,i)))===4);
        for(let j=0;j<i;j++){
            let m=(1<<i)|(1<<j),h=P.filter(s=>(s&m)===m).length;
            check(1<=h&&h<=3);
            for(let l=0;l<j;l++){
                let t=m|(1<<l),u=P.map(s=>pop(s&t));
                check(u.filter(x=>x===0).length<=3&&u.filter(x=>x===3).length<=1&&u.filter(x=>x>=2).length>=3);
            }
        }
    }
    let badR=[0,3,5,6,8,10,13,15], mass=[3,3,1,3,3,1,3,1];
    check(dot(badR.map(s=>R.g[s]),mass)===41&&sum(mass)===18);
    for(let i of seq(4))check(dot(badR.map(s=>bit(s,i)),mass)===8);
    let J=local(patterns.J);
    check(sum(J.states.map(s=>J.g[s]*4**pop(s)*5**(5-pop(s))))===131979);
}
// One representative for each multiset of nine rows. Add a column within
// equal-row classes, so the column always has exactly four ones.
function rows(k,callback){
    function add(i,p){
        if(i===k){callback(p);return;}
        let groups=[];
        for(let j=0;j<9;){
            let r=j;while(j<9&&p[j]===p[r])j++;
            groups.push([p[r],j-r]);
        }
        function rec(j,left,v){
            if(j===groups.length){
                if(left===0)add(i+1,v.sort((a,b)=>a-b));
                return;
            }
            let [s,m]=groups[j];
            for(let z=0;z<=Math.min(left,m);z++)
                rec(j+1,left-z,v.concat(Array(m-z).fill(s),Array(z).fill(s+(1<<i))));
        }
        rec(0,4,[]);
    }
    add(0,Array(9).fill(0));
}
function nine(H,name){
    let total=0,allowed=0,over=0,ok=0;
    let V=seq(H.k), pairs=V.flatMap(i=>seq(i).map(j=>(1<<i)|(1<<j)));
    let B=pos.map(i=>5**i);
    let delta=vec.map(z=>dot(z,B)), full=seq(3125).map(q=>sum(pos.map(i=>Math.floor(q/B[i])%5===4?1<<i:0)));
    let opt=H.offers.map(L=>L.slice().sort((x,y)=>pop(x)-pop(y)));
    let dates=new Uint32Array(10*3125);
    rows(H.k,P=>{
        total++;
        for(let p of pairs){
            let n=0;for(let s of P)if((s&p)===p)n++;
            if(n<1||n>3)return;
        }
        allowed++;
        let Q=P.slice().sort((a,b)=>H.g[b]-H.g[a]||opt[a].length-opt[b].length);
        let min=sum(Q.map(s=>H.g[s]));
        if(min>20){
            check(name==="D"&&min===21);
            check([3,5,6].some(z=>P.filter(s=>(s&z)===z).length===3));
            over++;return;
        }
        function solve(i,q,spare){
            if(i===9)return true;
            let key=i*3125+q;
            if(dates[key]===total)return false;
            dates[key]=total;
            let s=Q[i];
            for(let m of opt[s]){
                let extra=pop(m)-H.g[s];
                if(extra>spare)break;
                if(!(m&full[q])&&solve(i+1,q+delta[m],spare-extra))return true;
            }
            return false;
        }
        check(solve(0,0,20-min),"nine rows "+P.join());ok++;
    });
    check([total,allowed,over,ok].join()===(name==="R"?"2452,1318,0,1318":"158612,77766,27,77739"));
    log(name+"  nine rows / pair bounds / excess / extensions = "+[total,allowed,over,ok].join(" / "));
}
const graphs={};
for(let name of ["D","R","J","F"]){
    let H=graphs[name]=local(patterns[name]);
    testFan(name,H);
    testGroups(name,H);
}
smallFacts(graphs.D,graphs.R);
for(let name of ["R","D"]) nine(graphs[name],name);
log("BigInt primal-dual certificates = "+certificates);
log("ALL V24 CHECKS PASSED");
})();
