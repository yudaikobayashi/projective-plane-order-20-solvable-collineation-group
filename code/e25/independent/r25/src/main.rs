mod common;
mod rows1;
mod ext;
use common::*;
use std::collections::HashMap;

fn stats() {
    let g = S4::new();
    let n = 24usize.pow(4);
    let mut keys: HashMap<u128, u64> = HashMap::new();
    let mut reps = std::collections::HashSet::new();
    for x in 0..n {
        let b = block_from_index(x);
        *keys.entry(key(&g, &b)).or_insert(0) += 1;
        reps.insert(shift_rep(&g, &b));
    }
    println!("states {} keys {} shiftclasses {}", n, keys.len(), reps.len());
    let kv: Vec<(u128, u64)> = keys.into_iter().collect();
    let mut pass: u64 = 0;
    let mut sums: HashMap<u128, u64> = HashMap::new();
    for a in 0..kv.len() {
        for b in a..kv.len() {
            let s = kv[a].0 + kv[b].0;
            if le5(s) { pass += 1; if sums.len() < 200_000_000 { *sums.entry(s).or_insert(0) += 1; } }
        }
    }
    println!("keypairs(a<=b) pass {} distinct sums {}", pass, sums.len());
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if let Ok(h) = std::env::var("R25_H") { HH.store(h.parse().unwrap(), std::sync::atomic::Ordering::Relaxed); }
    match args[1].as_str() {
        "stats" => stats(),
        "rows1" => rows1::run(args[2].parse().unwrap(), &args[3]),
        "ext" => ext::run(&args[2], &args[3], args[4].parse().unwrap(), args.len() > 5 && args[5] == "allv"),
        "dump" => ext::dump(&args[2]),
        "canon" => rows1::canon_mode(&args[2]),
        _ => panic!("mode"),
    }
}
