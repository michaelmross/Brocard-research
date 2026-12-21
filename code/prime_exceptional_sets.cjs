// Exact arithmetic for note 1. Run with node prime_exceptional_sets.cjs
// No packages. The script checks exponent algebra, not the analytic theorems.
'use strict';
const assert = require('node:assert/strict');
function gcd(a,b) { return b ? gcd(b,a%b) : a<0n ? -a : a; }
class Rat {
  constructor(n,d=1n) {
    n=BigInt(n); d=BigInt(d); assert(d!==0n);
    const f=gcd(n,d)*(d<0n?-1n:1n);
    this.n=n/f; this.d=d/f;
  }
  add(t) { t=r(t); return new Rat(this.n*t.d+this.d*t.n,this.d*t.d); }
  mul(t) { t=r(t); return new Rat(this.n*t.n,this.d*t.d); }
  neg() { return this.mul(-1); }
  sub(t) { return this.add(r(t).neg()); }
  div(t) { t=r(t); return this.mul(new Rat(t.d,t.n)); }
  get sign() {return this.n>0n?1:this.n<0n?-1:0;}
  toString() {return this.d===1n?String(this.n):this.n+'/'+this.d;}
}
const r = t=>t instanceof Rat?t:new Rat(...String(t).split('/'));
const min = a=>a.reduce((s,t)=>s.sub(t).sign<0?s:t);
const max = a=>a.reduce((s,t)=>s.sub(t).sign>0?s:t);
function eq(x,y) {assert.equal(String(r(x)),String(r(y)));}
const form=(a=0,b=0,c=0)=>[a,b,c].map(r); // a+bx+cy
function combine(...parts) {
  return parts.reduce((acc,[k,h])=>acc.map((n,i)=>n.add(h[i].mul(k))),form());
}
const val=([a,b,c],[x,y])=>a.add(b.mul(x)).add(c.mul(y));
// Each polygon is bounded by construction. Input inequalities are f>=0.
function vertices(boundaries) {
  const out=new Map();
  for(const [a,b,c] of boundaries) for(const [d,e,f] of boundaries) {
    const det=b.mul(f).sub(c.mul(e));
    if(!det.sign) continue;
    const point=[c.mul(d).sub(a.mul(f)).div(det),a.mul(e).sub(b.mul(d)).div(det)];
    if(boundaries.every(h=>val(h,point).sign>=0)) out.set(String(point),point);
  }
  assert(out.size>=3);
  return [...out.values()];
}
function rect(x0,x1,y0,y1) {
  return [form(r(x0).neg(),1),form(x1,-1),form(r(y0).neg(),0,1),form(y1,0,-1)];
}
// Elementary-factor cap. Corners suffice for bilinear forms on rectangles.
const s=r('25/32'), v=r('7/32'), split=r('5/12'), half=r('1/2');
eq(s.add(v),1);
const hGap=(d,b)=>d.sub(half).add(b.mul(r(2).sub(d.mul(6))));
const corners=(box,f)=>vertices(box).map(([d,b])=>f(d,b));
eq(min(corners(rect(0,'1/8','1/3','1/2'),hGap)),'1/24');
eq(min(corners(rect(0,v,split,half),hGap)),'1/192');
console.log('Huxley off-diagonal gaps are at least 1/24 and 1/192.');
// Bourgain, ANTEDB Cor. 10.30 in log_X units.
// Each comparison after expanding positive parts is affine in (d,kappa)
// at fixed b, and affine in b at fixed (d,kappa). Thus full verification
// uses the two b endpoints times the vertices of the (d,kappa) polygon.
const kmax=r('1/100');
const Vcap=vertices([form('-1/8',1),form(v,-1,-1),form(0,0,1),form(kmax,0,-1)]);
assert.equal(Vcap.length,4);
const margins=Array.from({length:7},()=>[]);
const gap=r('1/100');
for(const b of [r('1/3'),split]) for(const [d,k] of Vcap) {
  const z=b.mul(d), e=k.mul(gap);
  const U=half.sub(b.mul(4)).add(z.mul(16)), W=r(1).sub(b.mul(4)).add(z.mul(8));
  const last=z.mul(4).sub(b), zero=r(0);
  const p=max([zero,U.sub(d)]).div(2).add(e), q=max([zero,W.sub(d)]).add(e);
  assert(p.sign>=0 && q.sign>=0);
  const terms=[q.add(z.mul(2)),p.add(q.div(2)).add(z.mul(2)),
    W.sub(q),U.sub(p.mul(2)),last.add(p.mul(4))];
  for (const t of terms) assert(d.sub(t).sub(e).sign>=0);
  // Huxley gives the required preliminary rho<=13/16 in length units.
  assert(d.mul(2).sub('13/16').sign<=0);
  assert(half.div(b).add(d.mul(6)).sub(2).sub('13/16').sign<=0);
  const obstructions=[z.mul(2),W.add(z.mul(2)).div(2),
    U.add(z.mul(4)).div(3),W.add(z.mul(4)).div(3),
    U.add(W).add(z.mul(4)).div(4),last,U.mul(2).add(last).div(3)];
  obstructions.forEach((x,i)=>{
    assert(d.sub(x).sub(k).sign>=0);
    margins[i].push(d.sub(x));
  });
}
const found=margins.map(min);
assert.equal(found.join(','),'1/48,1/48,0,11/288,0,25/96,1/96');
console.log('Bourgain base gaps: '+found.join(', ')+'.');
console.log('All seven gaps >= kappa. All five count bounds <= v - kappa/100.');
// Three-group polytope: x=b, y=c. a=1-b-c, 2c<=a<=b<=1/2.
const G=[...rect('2/5',half,0,'1/5'),form(-1,2,1),form(1,-1,-3)];
const V=vertices(G);
const diag=form('-1/2',1,'9/16');
eq(max(V.map(p=>val(diag,p))),'3/32');
eq(val(diag,[half,r('1/6')]),'3/32');
eq(max(V.map(p=>val(form('-1/2',1,'3/5'),p))),'1/10');
eq(max(V.map(p=>val(form('-1/2',1,'4/7'),p))),'2/21');
// Independent bounds for E on s>2u. Vertices for the b switch include
// the whole switching edge. For GM, both its middle and its last branch
// must work; Huxley can be applied independently to the same size class.
const gmV=vertices([...G,form('5/11',-1)]);
const hxV=vertices([...G,form('-5/11',1)]);
const upper=(f,Q)=>max(Q.map(p=>val(f,p)));
let gm=[],hx=[];
for(const loss of [form(),form('1/2',0,-3)]) {
  // 1/2-a = b+c-1/2. Terms in u,v cancel.
  for (const source of [form(0,'-2/5'),form('1/2','-8/5')]) {
    const E=combine([1,form('-1/2',1,1)],['1/3',form('1/2',-1)],['1/3',source],['1/3',loss]);
    gm.push(upper(E,gmV));
  }
  const H=combine([1,form('-1/2',1,1)],['1/2',form('1/2',-1)],['1/6',form('1/2',-2)],['1/3',loss]);
  hx.push(upper(H,hxV));
}
eq(max(gm),'1/11'); eq(max(hx),'1/11');
eq(r('3/32').sub(max(gm)),'1/352');
eq(r('1/3').sub('1/4'),'1/12');
eq(r('3/32').mul(2),'3/16');
eq(r('3/32').add('1/2'),'19/32');
eq(r('3/5').sub('19/32'),'1/160');
console.log('GM through b=5/11: '+gm.join(', ')+'. Huxley above: '+hx.join(', ')+'.');
console.log('Overall off-diagonal bound 1/11. Margin 1/352.');
// The next three examples concern only the indicated limiting inequalities.
// The cap lemma applies to elementary factors, hence also to B and C.
// "Omit Huxley" below means omitting its separate B bound in Section 5.
function witness(data,withHuxley,capB,target) {
  const [a,b,c,u,v,t]=data.map(r);
  const le=(x,y)=>assert(r(x).sub(r(y)).sign<=0);
  eq(a.add(b).add(c),1);
  le(c.mul(2),a); le(a,b); le(b,half); le('1/6',c);
  le('2/5',b); le(c,'1/5');
  if(capB) le(b.mul('7/32'),u);
  else eq(b.mul('7/32').sub(u),'1/992');
  le(c.mul('7/32'),v);
  assert(t.sub(u.mul(2)).sign>0);
  le(t,half.sub(b).add(u.mul(2))); le(t,v.mul(6));
  le(t,max([u.mul(4).sub(b.mul('2/5')),half.sub(b.mul('8/5')).add(u.mul(4))]));
  const hx=max([u.mul(2),half.sub(b.mul(2)).add(u.mul(6))]);
  eq(half.sub(a).add(t).sub(u.mul(2)).sub(v.mul(2)),target);
  if (withHuxley) eq(t,hx);
  else assert(hx.sub(t).sign<0);
}
witness(['4/11','5/11','2/11','5/44','1/22','3/11'],true,true,'1/11');
witness(['86/249','40/83','43/249','35/332','19/498','19/83'],false,true,'8/83');
witness(['32/93','15/31','16/93','13/124','7/186','7/31'],false,false,'3/31');
// Upper bounds when omitting the separate Huxley bound on B.
// For c<=1/6 the mean value on B plus the C cap gives E<=3/32.
// For c>=1/6 combine the three bounds on s (mean values on B,C^3, GM).
// Verify cancellation of u and v algebraically as well as the b switch.
eq(r('1/6').mul(r(1).sub(r('7/32').mul(2))),'3/32');
const base=form('-1/2',1,1);
const mB=form('1/2',-1), mC=form();
const gmBranches=[form(0,'-2/5'),form('1/2','-8/5')];
const gmAff=gmBranches.map(d=>combine([1,base],['1/3',mB],['1/3',mC],['1/3',d]));
eq(r(2).add(4).div(3),2); eq(r(6).div(3),2);
for (const [x,y,capB] of [['40/83','8/83',true],['15/31','3/31',false]]) {
  const region=[...G,form('-1/6',0,1)];
  const left=vertices([...region,form(x,-1)]);
  const right=vertices([...region,form(r(x).neg(),1)]);
  eq(max(gmAff.map(f=>upper(f,left))),y);
  let slope;
  if (capB) {
    // 2/3 of MV B, 1/3 of MV C^3 leave -2u/3, capped by -7b/48.
    eq(r(2).sub(r('2/3').mul(2)),'2/3'); eq(r('1/3').mul(6),2);
    slope=combine([1,base],['2/3',mB],['1/3',mC],['-2/3',form(0,'7/32')]);
  } else {
    // MV B leaves -2v, capped by -7c/16.
    slope=combine([1,base],[1,mB],[-2,form(0,0,'7/32')]);
  }
  eq(upper(slope,right),y);
  assert(r(y).sub('3/32').sign>0);
}
console.log('Section 5 without the separate Huxley bound: caps on B,C give 8/83; C alone gives 3/31.');
console.log('The 3/31 witness misses the B cap by 1/992. Huxley excludes both relaxed witnesses.');
// Elementary volume bound for the RH companion's odd-root certificate.
const d=r('9/20');
let price=r(0);
for(const k of [3,4]) {
  let w=r(2*(k-1)).div(k);
  for(let j=1;j<k;j++) w=w.mul(r(2).sub(d.mul(k))).div(d).div(j*j);
  price=price.add(w.div(r(2).sub(d.mul(k-1))));
}
eq(r(1).sub(price),'113251/312741');
assert(r(1).sub(price).sub('9/25').sign>0);
console.log('RH companion: the elementary limiting lower bound is 113251/312741 > 0.36.');
// Gafni--Tao with ANTEDB Tables 11.1 and 12.1, 19 December 2026.
// Work on [1/2,25/32], as in the comparison. Bracket the four
// irrational switching points with rational endpoints by integer squaring.
// Enlarge only the domain on which each numerical formula is maximized.
// We make no assertion about the underlying theorem outside its range.
function fixed(x) { return [r(x),r(x)]; }
function edge(a,sign,n,d) {
  // (a + sign*sqrt(n))/d
  const D=10n**12n, z=BigInt(n)*D*D;
  let low=0n, high=z+1n;
  while(high-low>1n) {
    const mid=(high+low)/2n;
    if(mid*mid<=z) low=mid; else high=mid;
  }
  assert(low*low<=z && high*high>z);
  const point=q=>r(a).add(new Rat(q,D).mul(sign)).div(d);
  const ans=sign===1 ? [point(low),point(high)] : [point(high),point(low)];
  assert(ans[1].sub(ans[0]).sub(new Rat(1,D)).sign<=0);
  return ans;
}
const grid=[fixed('1/2'),fixed('2/3'),fixed('5/7'),
  edge(626,-1,3301,785),edge(539,-1,42121,460),fixed('165/226'),
  edge(5831,1,60001,8240),fixed('42/55'),fixed('97/127'),
  fixed('79/103'),fixed('33/43'),fixed('84/109'),
  edge(1273,-1,128689,1184),fixed('25/32')];
// Each row [a,b,c,d] represents (1-x)A*(x) = (a+bx)/(c+dx).
const rows=[
 [10,-11,2,-1],[10,-11,2,-1],[75,-81,16,-8],
 [90,-95,6,10],[90,-88,15,2],[457,-546,122,-116],
 [90,-95,6,10],[18,-19,-66,90],[54,-57,-4,16],
 [18,-19,-54,74],[90,-95,-6,26],[18,-19,-18,27],[40,-36,-5,20]
];
assert.equal(rows.length,grid.length-1);
function energyPart(row,x) {
  const [a,b,c,d]=row.map(r);
  return a.add(b.mul(x)).div(c.add(d.mul(x)));
}
const maxima=rows.map((raw,i)=>{
  const [a,b,c,d]=raw.map(r),l=grid[i][0],h=grid[i+1][1];
  assert(grid[i+1][0].sub(grid[i][1]).sign>0);
  const den=x=>c.add(d.mul(x));
  assert(den(l).sign>0 && den(h).sign>0);
  const det=b.mul(c).sub(a.mul(d));
  const der=x=>r(4).add(det.div(den(x).mul(den(x)).mul(2)));
  const F=x=>x.mul(4).sub(3).add(energyPart(raw,x).div(2));
  // F is convex, or its monotone derivative has no sign change.
  assert(d.mul(det).sign<=0 || der(l).sign*der(h).sign>=0);
  return max([F(l),F(h)]);
});
const x=r('165/226'), A=r(15).div(x.mul(5).add(3));
assert(x.sub('7/10').sign>=0 && r('19/25').sub(x).sign>0);
eq(grid[5][0],x);
eq(energyPart(rows[4],x),energyPart(rows[5],x));
const energy=energyPart(rows[4],x).div(r(1).sub(x));
eq(A,'1130/501'); eq(energy,'10961/1891');
assert(A.sub(2).sign>0);
const mu2=r(1).sub(x).mul(A).div(2).add(x.mul(2)).sub(1);
const mu4=r(1).sub(x).mul(energy).div(2).add(x.mul(4)).sub(3);
eq(min([mu2,mu4]),'9845/14012'); eq(max(maxima),mu4);
eq(maxima[4],mu4); eq(maxima[5],mu4);
assert(max(maxima.slice(0,4)).sub(mu4).sign<0);
console.log('GT: all 13 Table 12.1 pieces through 25/32 checked, with 4 radical endpoints bracketed.');
console.log('At sigma=165/226: A='+A+', A*='+energy+', mu2='+mu2+', mu4='+mu4+'.');
console.log('Diagonal 3/32, root exponent 3/16, measure exponent 19/32. All checks passed.');
