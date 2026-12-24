// 行の延長(自作): t 行の配列に対し、新しい点類 f(20 か所 → 4 値、f(0,0) = v)で
// 既存の 20t 個の関数(全ずらし)とちょうど 5 か所で一致するものを、位置の分け方
//   左 = {k ∈ {0,1}} ∪ {(0,2),(1,2)}(10 か所、(0,0) を含む)、右 = 残り 10 か所
// の半分ずつの照合で全部求める。自己相関(T_u f と 5 か所一致、u = 1..4)で絞り、
// v = 0..3 の候補から「各位置で値が全部違い、ずらしとの相互相関も 5」の 4 個組 = 新しい行を作る。
// 記録: <prefix>.log に item ごとに 1 行(再開時は記録済みの item を飛ばす)、新しい配列は <prefix>.sol。
use crate::common::*;
use rustc_hash::FxHashMap;
use std::io::{BufRead, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

// 計数ベクトル: u64 × W、1 語に 3 ビット × 21 個(W は既存の関数の数 20t から決める)
fn low_mask() -> u64 { let mut m = 0u64; for f in 0..21 { m |= 1u64 << (3 * f); } m }
#[inline] fn add<const W: usize>(a: &[u64; W], b: &[u64; W]) -> [u64; W] { let mut o = [0u64; W]; for i in 0..W { o[i] = a[i] + b[i]; } o }
#[inline] fn sub<const W: usize>(a: &[u64; W], b: &[u64; W]) -> [u64; W] { let mut o = [0u64; W]; for i in 0..W { o[i] = a[i] - b[i]; } o }
#[inline] fn over5<const W: usize>(a: &[u64; W], low: u64) -> bool {
    // どこかの成分が 6 以上(成分は 7 以下を前提)
    a.iter().any(|&x| ((x >> 2) & (x >> 1) & low) != 0)
}
fn field(j: usize) -> (usize, usize) { (j / 21, 3 * (j % 21)) }

pub type Func = [u8; 20];

pub fn funcs_of_array(g: &S4, arr: &Vec<[[u8; 5]; 4]>) -> Vec<Func> {
    // 行 a、点類 i、ずらし u: F(b,k) = s^a_b(k-u)(i)
    let h = hh();
    let mut out = Vec::new();
    for row in arr {
        for u in 0..h { for i in 0..4 {
            let mut f = [0u8; 20];
            for b in 0..4 { for k in 0..h { f[b * h + k] = g.ap(row[b][(k + h - u) % h], i) as u8; } }
            out.push(f);
        }}
    }
    out
}
#[inline] pub fn tshift(f: &Func, u: usize) -> Func {
    let h = hh();
    let mut o = [0u8; 20];
    for b in 0..4 { for k in 0..h { o[b * h + k] = f[b * h + (k + h - u) % h]; } }
    o
}
#[inline] pub fn agree(f: &Func, h: &Func) -> usize { (0..4 * hh()).filter(|&p| f[p] == h[p]).count() }
pub fn autocorr_ok(f: &Func) -> bool { let h = hh(); (1..h).all(|u| agree(f, &tshift(f, u)) == h) }

fn positions() -> (Vec<usize>, Vec<usize>) {
    // 位置を (k, b) の順に並べ、前半を左、後半を右(h = 5 なら 左 = {k ≤ 1} ∪ {(0,2),(1,2)})
    let h = hh();
    let mut all = Vec::new();
    for k in 0..h { for b in 0..4 { all.push(b * h + k); } }
    let n = 4 * h;
    let mut left: Vec<usize> = all[..n / 2].to_vec();
    let right: Vec<usize> = all[n / 2..].to_vec();
    left.sort();
    assert_eq!(left[0], 0);
    (left, right)
}

fn dfs<const W: usize, F: FnMut(&[u64; W], u32)>(pos: &[usize], d: usize, cur: [u64; W], code: u32, inc: &Vec<[[u64; W]; 4]>, low: u64, out: &mut F) {
    if d == pos.len() { out(&cur, code); return; }
    for w in 0..4u32 {
        let nv = add(&cur, &inc[pos[d]][w as usize]);
        if over5(&nv, low) { continue; }
        dfs(pos, d + 1, nv, code | (w << (2 * d)), inc, low, out);
    }
}

pub struct ExtResult { pub ncompat: [usize; 4], pub nauto: [usize; 4], pub rows: Vec<[Func; 4]>, pub compat: Vec<Func> }

pub fn extend(g: &S4, arr: &Vec<[[u8; 5]; 4]>, always_all_v: bool) -> ExtResult {
    let nf = 20 * arr.len();
    match (nf + 20) / 21 { 1 => extend_w::<1>(g, arr, always_all_v), 2 => extend_w::<2>(g, arr, always_all_v),
        3 => extend_w::<3>(g, arr, always_all_v), 4 => extend_w::<4>(g, arr, always_all_v), _ => panic!() }
}

fn extend_w<const W: usize>(g: &S4, arr: &Vec<[[u8; 5]; 4]>, always_all_v: bool) -> ExtResult {
    let low = low_mask();
    let old = funcs_of_array(g, arr);
    let nf = old.len();
    assert!(nf <= 21 * W);
    let mut inc = vec![[[0u64; W]; 4]; 20];
    let h = hh();
    let n = 4 * h;
    for (j, f) in old.iter().enumerate() {
        let (wd, sh) = field(j);
        for p in 0..n { inc[p][f[p] as usize][wd] += 1u64 << sh; }
    }
    let mut fives = [0u64; W];
    for j in 0..nf { let (wd, sh) = field(j); fives[wd] += (h as u64) << sh; }
    let (left, right) = positions();
    let okh = |v: &[u64; W]| -> bool { h >= 5 || (0..nf).all(|j| { let (wd, sh) = field(j); ((v[wd] >> sh) & 7) as usize <= h }) };
    let mut res = ExtResult { ncompat: [0; 4], nauto: [0; 4], rows: Vec::new(), compat: Vec::new() };
    let mut cand: Vec<Vec<Func>> = vec![Vec::new(); 4];
    for v0 in 0..4usize {
        if v0 > 0 && !always_all_v && cand[0].is_empty() { break; }
        // 左(f(0,0) = v0)の表: 計数ベクトル → 符号の連結リスト
        let mut head: FxHashMap<[u64; W], u32> = FxHashMap::default();
        let mut next: Vec<u32> = Vec::new();
        let mut codes: Vec<u32> = Vec::new();
        dfs(&left[1..], 0, inc[0][v0], 0, &inc, low, &mut |v: &[u64; W], c: u32| {
            if !okh(v) { return; }
            let idx = codes.len() as u32;
            codes.push(c);
            let e = head.entry(*v).or_insert(u32::MAX);
            next.push(*e);
            *e = idx;
        });
        // 右を流して照合
        let mut found: Vec<(u32, u32)> = Vec::new();
        dfs(&right, 0, [0u64; W], 0, &inc, low, &mut |v: &[u64; W], rc: u32| {
            if !okh(v) { return; }
            let need = sub(&fives, v);
            if let Some(&hd) = head.get(&need) {
                let mut x = hd;
                while x != u32::MAX { found.push((codes[x as usize], rc)); x = next[x as usize]; }
            }
        });
        for (lc, rc) in found {
            let mut f = [0u8; 20];
            f[0] = v0 as u8;
            for (d, &p) in left[1..].iter().enumerate() { f[p] = ((lc >> (2 * d)) & 3) as u8; }
            for (d, &p) in right.iter().enumerate() { f[p] = ((rc >> (2 * d)) & 3) as u8; }
            // 定義から再検査
            assert!(old.iter().all(|x| agree(&f, x) == h));
            res.ncompat[v0] += 1;
            res.compat.push(f);
            if autocorr_ok(&f) { res.nauto[v0] += 1; cand[v0].push(f); }
        }
    }
    if cand.iter().all(|c| !c.is_empty()) {
        let compat = |a: &Func, b: &Func| -> bool {
            agree(a, b) == 0 && (1..h).all(|u| agree(a, &tshift(b, u)) == h)
        };
        for f0 in &cand[0] {
            let c1: Vec<&Func> = cand[1].iter().filter(|f| compat(f0, f)).collect();
            if c1.is_empty() { continue; }
            let c2: Vec<&Func> = cand[2].iter().filter(|f| compat(f0, f)).collect();
            let c3: Vec<&Func> = cand[3].iter().filter(|f| compat(f0, f)).collect();
            for f1 in &c1 { for f2 in &c2 {
                if !compat(f1, f2) { continue; }
                for f3 in &c3 {
                    if compat(f1, f3) && compat(f2, f3) { res.rows.push([*f0, **f1, **f2, **f3]); }
                }
            }}
        }
    }
    res
}

// 4 個の関数(f_i(b,k))→ 行のブロック s_b(k)(i) = f_i(b,k)
pub fn row_of_funcs(g: &S4, fs: &[Func; 4]) -> [[u8; 5]; 4] {
    let mut row = [[0u8; 5]; 4];
    let h = hh();
    for b in 0..4 { for k in 0..h {
        let v = [fs[0][b * h + k], fs[1][b * h + k], fs[2][b * h + k], fs[3][b * h + k]];
        row[b][k] = g.p.iter().position(|w| *w == v).expect("not a permutation") as u8;
    }}
    row
}

pub fn parse_array(line: &str) -> Vec<[[u8; 5]; 4]> {
    let h = hh();
    let xs: Vec<u8> = line.split_whitespace().map(|x| x.parse().unwrap()).collect();
    assert!(xs.len() % (4 * h) == 0);
    let mut arr = Vec::new();
    for r in 0..xs.len() / (4 * h) {
        let mut row = [[0u8; 5]; 4];
        for b in 0..4 { for k in 0..h { row[b][k] = xs[r * 4 * h + b * h + k]; } }
        arr.push(row);
    }
    arr
}
pub fn array_str(arr: &Vec<[[u8; 5]; 4]>) -> String {
    let mut s = String::new();
    for row in arr { for b in 0..4 { for k in 0..hh() { s.push_str(&format!("{} ", row[b][k])); } } }
    s.trim_end().to_string()
}

// 配列全体を定義から検査(条件 (E)): 違う (a,u) の 2 関数は 5 か所、同じ (a,u) の違う i は 0 か所
pub fn check_array(g: &S4, arr: &Vec<[[u8; 5]; 4]>) -> bool {
    let fs = funcs_of_array(g, arr);
    for x in 0..fs.len() { for y in x + 1..fs.len() {
        let same_line = x / 4 == y / 4; // (a,u) が同じ
        let a = agree(&fs[x], &fs[y]);
        if same_line { if a != 0 { return false; } } else if a != hh() { return false; }
    }}
    true
}

pub fn run(input: &str, prefix: &str, nthreads: usize, always_all_v: bool) {
    let g = S4::new();
    let lines: Vec<String> = std::io::BufReader::new(std::fs::File::open(input).unwrap()).lines().map(|l| l.unwrap()).filter(|l| !l.trim().is_empty()).collect();
    let logp = format!("{}.log", prefix);
    let mut done = std::collections::HashSet::new();
    if let Ok(f) = std::fs::File::open(&logp) {
        for l in std::io::BufReader::new(f).lines() { let l = l.unwrap(); if let Some(x) = l.split_whitespace().next() { if let Ok(i) = x.parse::<usize>() { done.insert(i); } } }
    }
    eprintln!("items {} already {}", lines.len(), done.len());
    let logf = Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(&logp).unwrap());
    let solf = Mutex::new(std::fs::OpenOptions::new().create(true).append(true).open(format!("{}.sol", prefix)).unwrap());
    let next = AtomicUsize::new(0);
    std::thread::scope(|s| {
        for _ in 0..nthreads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= lines.len() { break; }
                if done.contains(&i) { continue; }
                let arr = parse_array(&lines[i]);
                assert!(check_array(&g, &arr), "input array {} violates (E)", i);
                let r = extend(&g, &arr, always_all_v);
                let mut sols = String::new();
                for fs in &r.rows {
                    let mut a2 = arr.clone();
                    a2.push(row_of_funcs(&g, fs));
                    assert!(check_array(&g, &a2));
                    sols.push_str(&format!("{} {}\n", i, array_str(&a2)));
                }
                if !sols.is_empty() { let mut sf = solf.lock().unwrap(); sf.write_all(sols.as_bytes()).unwrap(); sf.flush().unwrap(); }
                let mut lf = logf.lock().unwrap();
                writeln!(lf, "{} compat {} {} {} {} auto {} {} {} {} rows {}", i, r.ncompat[0], r.ncompat[1], r.ncompat[2], r.ncompat[3], r.nauto[0], r.nauto[1], r.nauto[2], r.nauto[3], r.rows.len()).unwrap();
                lf.flush().unwrap();
            });
        }
    });
}

// 与えた配列(t 行)ごとに、既存の関数と 5 か所ずつ一致する f をすべて(v = 0..3)出す
pub fn dump(input: &str) {
    let g = S4::new();
    for (i, line) in std::fs::read_to_string(input).unwrap().lines().enumerate() {
        if line.trim().is_empty() { continue; }
        let arr = parse_array(line);
        let r = extend(&g, &arr, true);
        for f in &r.compat {
            let s: Vec<String> = f[..4 * hh()].iter().map(|x| x.to_string()).collect();
            println!("{} {}", i, s.join(""));
        }
    }
}
