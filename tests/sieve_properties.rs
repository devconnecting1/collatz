#[path = "../main.rs"]
mod collatz;

use collatz::{descent_sieve, doubleeven, growth_sieve, lookahead_maxval, mod9_sieve_keeps, path_merging_sieve, DENOMINATOR, NUMERATOR, STEPSIZEINITIAL};
use std::collections::HashSet;

fn t(n:u128)->u128 { if n&1==0 {n/2} else {(3*n+1)/2} }
fn pow3(e:u32)->u128 {(0..e).fold(1u128,|v,_|v*3)}
fn trajectory(mut n:u128,k:u32)->(u128,u32,u32) {
 let(mut f,mut trailing)=(0u32,0u32);
 for _ in 0..k { if n&1==0 {n/=2;trailing+=1;} else {n=(3*n+1)/2;f+=1;trailing=0;} }
 (n,f,trailing)
}
fn reference_doubleeven(bits:u32,i:usize)->bool {
 if i>=STEPSIZEINITIAL || ((bits>>i)&1)==0 {return false;}
 let mut j=i; while j<STEPSIZEINITIAL && ((bits>>j)&1)!=0 {j+=1;}
 j>i && j+1<STEPSIZEINITIAL && ((bits>>j)&1)==0 && ((bits>>(j+1))&1)==0
}
fn reference_score(bits:u32)->i32 {
 let(mut cur,mut max,mut evens,mut seen)=(0i32,0i32,0u32,false);
 for i in 0..STEPSIZEINITIAL {
  if ((bits>>i)&1)!=0 {
   if cur+NUMERATOR as i32>max && reference_doubleeven(bits,i) {max=cur+NUMERATOR as i32;}
   cur-=(DENOMINATOR-NUMERATOR) as i32;evens=0;seen=true;
  } else {
   cur+=NUMERATOR as i32;evens+=1;
   if seen && evens%2==0 {max=max.max(cur+(DENOMINATOR-NUMERATOR) as i32);}
  }
  max=max.max(cur);
 }
 max
}
#[test] fn mod9_preimages_are_smaller_and_reach_the_target() {
 let mut removed=0usize;
 for n in 2u128..=200_000 {
  let r=(n%9) as u32;let keep=mod9_sieve_keeps(r);
  assert_eq!(keep,!matches!(r,2|4|5|8));if keep {continue;}removed+=1;
  if n%3==2 {let p=(2*n-1)/3;assert!(p<n);assert_eq!(t(p),n);}
  else {assert_eq!(r,4);let p=(8*n-5)/9;assert!(p<n);let mut q=p;for _ in 0..3 {q=t(q);}assert_eq!(q,n);}
 }
 assert!(removed>0);
}
#[test] fn descent_certifies_affine_families() {
 let mut certs=0usize;
 for k in 1u32..=12 {let modulus=1u128<<k;for r in 1u128..modulus {
  let(m,f,_)=trajectory(r,k);if !descent_sieve(m,r){continue;}certs+=1;assert!(pow3(f)<modulus);
  for a in 0u128..=4 {let n=r+a*modulus;let actual=trajectory(n,k).0;assert_eq!(actual,m+pow3(f)*a);assert!(actual<n);}
 }} assert!(certs>0);
}
#[test] fn path_merging_matches_mod3_and_has_smaller_preimages() {
 let mut hits=0usize;
 for start in 2u128..=30_000 {let(mut m,mut f,mut trailing,mut seen)=(start,0u32,0u32,false);
  for k in 1u32..=32 {
   if m&1==0 {m/=2;trailing+=1;} else {m=(3*m+1)/2;f+=1;trailing=0;seen=true;}
   if !seen {continue;}assert_eq!(m%3==2,trailing%2==0);
   if path_merging_sieve(k,f,trailing) {hits+=1;assert_eq!(m%3,2);let p=(2*m-1)/3;assert!(p<start);assert_eq!(t(p),m);
    for a in 0u128..=3 {let n=start+a*(1u128<<k);let family=m+pow3(f)*a;assert_eq!(trajectory(n,k).0,family);let q=(2*family-1)/3;assert!(q<n);assert_eq!(t(q),family);}
   }
  }
 } assert!(hits>0);
}
#[test] fn growth_cutoff_is_strict_for_exact_integer_powers() {
 let mut hits=0;
 for k in 1u32..=64 {for f in 0u32..=k {
  if growth_sieve(k,f) {hits+=1;assert!(pow3(f)<(1u128<<k));}
  for evens in [0u32,1,2,4,6] {if path_merging_sieve(k,f,evens){assert!(pow3(f-1)<(1u128<<(k-1)));}}
 }} assert!(hits>0);
}
#[test] fn doubleeven_matches_independent_suffix_scan() {
 for bits in 0u32..(1u32<<16) {for i in 0..STEPSIZEINITIAL {assert_eq!(doubleeven(bits,i),reference_doubleeven(bits,i),"{bits:#x} @ {i}");}}
 let mut s=0x9e3779b9u32;for _ in 0..200_000 {s^=s<<13;s^=s>>17;s^=s<<5;let bits=s&((1u32<<STEPSIZEINITIAL)-1);for i in 0..STEPSIZEINITIAL {assert_eq!(doubleeven(bits,i),reference_doubleeven(bits,i));}}
}
#[test] fn production_lookahead_score_matches_independent_reference() {
 for bits in 0u32..(1u32<<16) {assert_eq!(lookahead_maxval(bits),reference_score(bits),"{bits:#x}");}
 let mut s=0x243f6a88u32;for _ in 0..200_000 {s^=s<<13;s^=s>>17;s^=s<<5;let bits=s&((1u32<<STEPSIZEINITIAL)-1);assert_eq!(lookahead_maxval(bits),reference_score(bits));}
}
#[test] fn odd_even_even_preimage_lemma_holds_for_small_starts() {
 let mut witnesses=0;
 for start in 3u128..=50_000 {if start&1==0 {continue;}let(mut v,mut odd_run)=(start,0u32);
  while v&1==1 && odd_run<64 {v=t(v);odd_run+=1;}
  if odd_run==0 || v&1!=0 || (v/2)&1!=0 {continue;}witnesses+=1;
  let p=(start-1)/2;assert!(p<start);let mut orbit=HashSet::new();let mut x=start;for _ in 0..2048 {orbit.insert(x);x=t(x);}
  let mut y=p;let mut joined=false;for _ in 0..2048 {if orbit.contains(&y){joined=true;break;}y=t(y);}
  assert!(joined,"OEE preimage paths failed to join for {start}");
 } assert!(witnesses>0);
}