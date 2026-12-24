// 行 1 の列挙(自作の分け方): 鍵の G96 軌道の代表 k1 を 1 ブロック目に固定し、残り 3 ブロックを
// 「R = T - k1 以下の鍵の対の表」+「k2 の総当たり」で求める。類の多重集合を G96 の標準形で重複除去。
use crate::common::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

pub const HI: u128 = 0x8888_8888_8888_8888_8888_8888_8888_8888;
// 成分ごとに a ≤ b(成分は 0..7 を前提)
#[inline] pub fn le(a: u128, b: u128) -> bool { (((b | HI) - a) & HI) == HI }

pub struct Classes {
    pub g: S4,
    pub cls_of_state: Vec<u32>,
    pub rep: Vec<Block>,       // 類の代表ブロック(block_index 最小)
    pub size: Vec<u64>,        // 類の大きさ(5 か 1)
    pub ckey: Vec<u32>,        // 類の鍵番号
    pub keys: Vec<u128>,
    pub kmult: Vec<u64>,       // 鍵ごとの状態数
    pub by_key: Vec<Vec<u32>>,
    pub img: Vec<Vec<u32>>,    // img[e][c], e = rho*4 + (r-1)
    pub kimg: Vec<Vec<u32>>,
}

pub fn build() -> Classes {
    let g = S4::new();
    let n = nstates();
    let mut repidx = vec![0usize; n];
    for x in 0..n { repidx[x] = shift_rep(&g, &block_from_index(x)); }
    let mut reps: Vec<usize> = repidx.clone();
    reps.sort(); reps.dedup();
    let mut id_of = FxHashMap::default();
    for (i, &r) in reps.iter().enumerate() { id_of.insert(r, i as u32); }
    let cls_of_state: Vec<u32> = repidx.iter().map(|r| id_of[r]).collect();
    let nc = reps.len();
    let rep: Vec<Block> = reps.iter().map(|&r| block_from_index(r)).collect();
    let mut size = vec![0u64; nc];
    for x in 0..n { size[cls_of_state[x] as usize] += 1; }
    let mut kid: FxHashMap<u128, u32> = FxHashMap::default();
    let mut keys = Vec::new();
    let mut kmult = Vec::new();
    let mut ckey = vec![0u32; nc];
    for c in 0..nc {
        let k = key(&g, &rep[c]);
        let id = *kid.entry(k).or_insert_with(|| { keys.push(k); kmult.push(0); (keys.len() - 1) as u32 });
        ckey[c] = id;
        kmult[id as usize] += size[c];
    }
    // 状態ごとの鍵が類の鍵と同じか(ずらしで鍵は不変のはず)
    for x in (0..n).step_by(7) { assert_eq!(key(&g, &block_from_index(x)), keys[ckey[cls_of_state[x] as usize] as usize]); }
    let mut by_key = vec![Vec::new(); keys.len()];
    for c in 0..nc { by_key[ckey[c] as usize].push(c as u32); }
    let us = units();
    let ne = 24 * us.len();
    let mut img = vec![vec![0u32; nc]; ne];
    let mut kimg = vec![vec![u32::MAX; keys.len()]; ne];
    for rho in 0..24u8 { for (ri, &r) in us.iter().enumerate() {
        let e = rho as usize * us.len() + ri;
        for c in 0..nc {
            let b = rmul(&conj(&g, &rep[c], rho), r);
            let d = cls_of_state[block_index(&b)];
            img[e][c] = d;
            let (kc, kd) = (ckey[c] as usize, ckey[d as usize]);
            if kimg[e][kc] == u32::MAX { kimg[e][kc] = kd; } else { assert_eq!(kimg[e][kc], kd); }
        }
    }}
    Classes { g, cls_of_state, rep, size, ckey, keys, kmult, by_key, img, kimg }
}

pub fn canon(cl: &Classes, m: [u32; 4]) -> [u32; 4] {
    let mut best = [u32::MAX; 4];
    for e in 0..cl.img.len() {
        let mut t = [cl.img[e][m[0] as usize], cl.img[e][m[1] as usize], cl.img[e][m[2] as usize], cl.img[e][m[3] as usize]];
        t.sort();
        if t < best { best = t; }
    }
    best
}

fn orderings(m: &[u32; 4]) -> u64 {
    // 4! / Π(重複度)!
    let mut cnt: Vec<u64> = Vec::new();
    let mut i = 0;
    while i < 4 { let mut j = i; while j < 4 && m[j] == m[i] { j += 1; } cnt.push((j - i) as u64); i = j; }
    let f = |x: u64| (1..=x).product::<u64>();
    24 / cnt.iter().map(|&c| f(c)).product::<u64>()
}

pub fn run(nthreads: usize, out: &str) {
    println!("h = {}", hh());
    let cl = build();
    let nk = cl.keys.len();
    println!("classes {} keys {}", cl.rep.len(), nk);
    // 鍵の G96 軌道
    let mut orb = vec![u32::MAX; nk];
    let mut kreps: Vec<(u32, u64)> = Vec::new(); // (代表, 軌道の大きさ)
    for k in 0..nk {
        if orb[k] != u32::MAX { continue; }
        let mut members = FxHashSet::default();
        for e in 0..cl.img.len() { members.insert(cl.kimg[e][k]); }
        for &m in &members { orb[m as usize] = k as u32; }
        kreps.push((k as u32, members.len() as u64));
    }
    println!("key orbits {}", kreps.len());
    let t = target();
    let next = AtomicUsize::new(0);
    let total_n = Mutex::new(0u128);
    let all = Mutex::new(FxHashSet::<[u32; 4]>::default());
    let ngen = AtomicUsize::new(0);
    std::thread::scope(|s| {
        for _ in 0..nthreads {
            s.spawn(|| {
                let mut local = FxHashSet::<[u32; 4]>::default();
                loop {
                    let idx = next.fetch_add(1, Ordering::SeqCst);
                    if idx >= kreps.len() { break; }
                    let (k1, osz) = kreps[idx];
                    let rr = t - cl.keys[k1 as usize];
                    let f: Vec<u32> = (0..nk as u32).filter(|&k| le(cl.keys[k as usize], rr)).collect();
                    let mut pm: FxHashMap<u128, Vec<(u32, u32)>> = FxHashMap::default();
                    for a in 0..f.len() {
                        let ka = cl.keys[f[a] as usize];
                        for b in a..f.len() {
                            let sm = ka + cl.keys[f[b] as usize];
                            if le5(sm) && le(sm, rr) { pm.entry(sm).or_default().push((a as u32, b as u32)); }
                        }
                    }
                    let mut m3: u128 = 0;
                    for a in 0..f.len() {
                        let rem = rr - cl.keys[f[a] as usize];
                        if let Some(v) = pm.get(&rem) {
                            for &(b, c) in v {
                                if b < a as u32 { continue; }
                                let tri = [f[a], f[b as usize], f[c as usize]];
                                // 鍵の順序つき 3 組の数 × 状態数
                                let mut tk = tri; tk.sort();
                                let ord = if tk[0] == tk[2] { 1 } else if tk[0] == tk[1] || tk[1] == tk[2] { 3 } else { 6 };
                                m3 += ord as u128 * (cl.kmult[tri[0] as usize] * cl.kmult[tri[1] as usize] * cl.kmult[tri[2] as usize]) as u128;
                                for &c1 in &cl.by_key[k1 as usize] {
                                    for &c2 in &cl.by_key[tri[0] as usize] {
                                        for &c3 in &cl.by_key[tri[1] as usize] {
                                            for &c4 in &cl.by_key[tri[2] as usize] {
                                                let mut m = [c1, c2, c3, c4]; m.sort();
                                                local.insert(canon(&cl, m));
                                                ngen.fetch_add(1, Ordering::Relaxed);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    *total_n.lock().unwrap() += osz as u128 * cl.kmult[k1 as usize] as u128 * m3;
                    if idx % 50 == 0 { eprintln!("rep {} / {}  |F| {} pairs-sums {}", idx, kreps.len(), f.len(), pm.len()); }
                }
                all.lock().unwrap().extend(local);
            });
        }
    });
    let ntot = *total_n.lock().unwrap();
    let all = all.into_inner().unwrap();
    println!("N (ordered normalized rows, key count) = {}", ntot);
    println!("generated {} canonical classes {}", ngen.load(Ordering::SeqCst), all.len());
    // 軌道の大きさの和
    let mut v: Vec<[u32; 4]> = all.into_iter().collect();
    v.sort();
    let mut osum: u128 = 0;
    for m in &v {
        let mut ims = FxHashSet::default();
        for e in 0..cl.img.len() {
            let mut t2 = [cl.img[e][m[0] as usize], cl.img[e][m[1] as usize], cl.img[e][m[2] as usize], cl.img[e][m[3] as usize]];
            t2.sort(); ims.insert(t2);
        }
        for im in &ims {
            osum += orderings(im) as u128 * im.iter().map(|&c| cl.size[c as usize]).product::<u64>() as u128;
        }
    }
    println!("orbit sum = {}  {}", osum, if osum == ntot { "MATCH" } else { "MISMATCH" });
    let mut fo = std::io::BufWriter::new(std::fs::File::create(out).unwrap());
    for m in &v {
        // 4 ブロック × s(0..4) を S4 の番号で、ブロックは類の代表
        let mut line = String::new();
        for &c in m { for k in 0..hh() { line.push_str(&format!("{} ", cl.rep[c as usize][k])); } }
        writeln!(fo, "{}", line.trim_end()).unwrap();
    }
}

// 与えた配列の行 1 を正規化(s_b(0) = id)して、行 1 の一覧と同じ書式の標準形を出す
pub fn canon_mode(input: &str) {
    let cl = build();
    let h = hh();
    for line in std::fs::read_to_string(input).unwrap().lines() {
        let xs: Vec<u8> = line.split_whitespace().map(|x| x.parse().unwrap()).collect();
        if xs.is_empty() { continue; }
        let mut m = [0u32; 4];
        for b in 0..4 {
            let mut s = [0u8; 5];
            for k in 0..h { s[k] = xs[b * h + k]; }
            let blk = renorm(&cl.g, s);
            m[b] = cl.cls_of_state[block_index(&blk)];
        }
        m.sort();
        let c = canon(&cl, m);
        let mut out = String::new();
        for &x in &c { for k in 0..h { out.push_str(&format!("{} ", cl.rep[x as usize][k])); } }
        println!("{}", out.trim_end());
    }
}
