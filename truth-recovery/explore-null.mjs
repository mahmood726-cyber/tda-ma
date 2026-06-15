// Exploratory: does a calibrated permutation/parametric null fix the over-detection
// while retaining power? Statistic = max finite H0 persistence. Null = B samples of
// k iid N(0,1), standardized the same way; flag if observed max-gap > 95th pct null.
// Because the engine standardizes to unit variance, homogeneous data ~ N(0,1) (FP
// should be ~0.05) and clustered data standardizes to two tight clumps (big gap).
import { computeH0, standardize, euclideanDistanceMatrix } from './engine.mjs';

function makeRng(seed){let a=seed>>>0;return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return((t^(t>>>14))>>>0)/4294967296;};}
function randn(rng){let u1=rng(),u2=rng();if(u1<1e-12)u1=1e-12;return Math.sqrt(-2*Math.log(u1))*Math.cos(2*Math.PI*u2);}

function gen(rng,k,scenario,tau,gap,seLo=0.08,seHi=0.30){
  const studies=[];
  for(let i=0;i<k;i++){
    const se=Math.exp(Math.log(seLo)+(Math.log(seHi)-Math.log(seLo))*rng());
    let mean=0; if(scenario==='twoCluster') mean=(i<k/2?-gap/2:gap/2);
    studies.push({effect: mean+tau*randn(rng)+se*randn(rng)});
  }
  return studies;
}
function maxPersist(studies){
  const z=standardize(studies,['effect']);
  const D=euclideanDistanceMatrix(z);
  const h0=computeH0(D);
  let m=0; for(const f of h0) if(isFinite(f.persistence)&&f.persistence>m) m=f.persistence;
  return m;
}
// calibrated: is observed max-gap > 95th pct of null max-gaps (k iid N(0,1))?
function isSigCalibrated(studies, rng, B=200){
  const k=studies.length;
  const obs=maxPersist(studies);
  const nulls=[];
  for(let b=0;b<B;b++){
    const ns=[]; for(let i=0;i<k;i++) ns.push({effect: randn(rng)});
    nulls.push(maxPersist(ns));
  }
  nulls.sort((a,b)=>a-b);
  const crit=nulls[Math.floor(0.95*B)];
  return obs>crit;
}

function cell(k,scenario,tau,gap,reps,seed0,B){
  const rng=makeRng(seed0); let sig=0;
  for(let r=0;r<reps;r++){ if(isSigCalibrated(gen(rng,k,scenario,tau,gap),rng,B)) sig++; }
  return +(sig/reps).toFixed(3);
}

const reps=400, B=120;
const out=[];
out.push(`calibrated-null exploration  reps=${reps}/cell  B=${B}\n`);
out.push('## FALSE-positive on HOMOGENEOUS (want ~0.05)');
out.push('  k | P(sig)');
for(const k of [8,15,30]) out.push(`${String(k).padStart(3)} | ${cell(k,'homogeneous',0.05,0,reps,777+k,B)}`);
out.push('\n## POWER on 2-CLUSTER (want high)');
out.push('  k  gap | P(sig)');
for(const k of [15,30]) for(const gap of [0.5,1.0,2.0]) out.push(`${String(k).padStart(3)} ${String(gap).padStart(4)} | ${cell(k,'twoCluster',0.05,gap,reps,777+k+gap,B)}`);
console.log(out.join('\n'));
