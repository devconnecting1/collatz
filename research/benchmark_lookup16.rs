#[path = "../main.rs"]
mod collatz;

use collatz::{precompute_multistep_array,STEPSIZE};use std::hint::black_box;use std::time::Instant;

fn step(x:u128)->u128 {let n=x-1;if n&1==0 {n/2+1} else {(3*n+1)/2+1}}
fn scalar(mut x:u128)->u128 {for _ in 0..STEPSIZE {x=step(x);}x}
fn lookup(x:u128,t:&[u32])->u128 {let p=t[(x as usize)&((1usize<<STEPSIZE)-1)];let f=3u32.pow(p&0x1f) as u128;(x>>STEPSIZE)*f+(p>>5) as u128}
fn main(){
 let mut table=vec![0u32;1usize<<STEPSIZE];precompute_multistep_array(&mut table);
 let(samples,rounds)=(250_000usize,7usize);let mut seed=0x6a09e667f3bcc909u64;let mut inputs=Vec::with_capacity(samples);
 for _ in 0..samples {seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;inputs.push((((seed.rotate_left(19) as u128)<<STEPSIZE)|((seed as u16) as u128)).max(1));}
 let(mut scalar_ns,mut lookup_ns)=(Vec::new(),Vec::new());let mut expected=0u128;
 for round in 0..rounds {let start=Instant::now();let mut sum=0u128;for &x in &inputs {sum=sum.wrapping_add(black_box(scalar(black_box(x))));}let ns=start.elapsed().as_nanos();if round==0 {expected=sum;}else{assert_eq!(sum,expected);}scalar_ns.push(ns);
  let start=Instant::now();let mut sum_lookup=0u128;for &x in &inputs {sum_lookup=sum_lookup.wrapping_add(black_box(lookup(black_box(x),&table)));}let ns_lookup=start.elapsed().as_nanos();assert_eq!(sum_lookup,expected);lookup_ns.push(ns_lookup);
 }
 scalar_ns.sort_unstable();lookup_ns.sort_unstable();let a=scalar_ns[rounds/2];let b=lookup_ns[rounds/2];
 println!("samples={samples}");println!("rounds={rounds}");println!("scalar_median_ns={a}");println!("lookup_median_ns={b}");println!("speedup={:.4}",a as f64/b as f64);println!("checksum={expected}");
}