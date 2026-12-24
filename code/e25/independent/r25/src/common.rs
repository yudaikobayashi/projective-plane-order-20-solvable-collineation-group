// 共通部分: S4 の表、ブロック(s(0..4))、鍵、対称性
#![allow(dead_code)]

pub struct S4 {
    pub p: Vec<[u8; 4]>,          // 24 個の置換(辞書順、0 = id)
    pub mul: [[u8; 24]; 24],      // mul[a][b] = a∘b  ((a∘b)(i) = a(b(i)))
    pub inv: [u8; 24],
}

impl S4 {
    pub fn new() -> S4 {
        let mut p = Vec::new();
        for a in 0..4u8 { for b in 0..4u8 { for c in 0..4u8 { for d in 0..4u8 {
            let v = [a, b, c, d];
            let mut seen = [false; 4];
            let mut ok = true;
            for &x in &v { if seen[x as usize] { ok = false; } seen[x as usize] = true; }
            if ok { p.push(v); }
        }}}}
        assert_eq!(p.len(), 24);
        let idx = |v: [u8; 4], p: &Vec<[u8; 4]>| p.iter().position(|w| *w == v).unwrap() as u8;
        let mut mul = [[0u8; 24]; 24];
        let mut inv = [0u8; 24];
        for a in 0..24 { for b in 0..24 {
            let mut v = [0u8; 4];
            for i in 0..4 { v[i] = p[a][p[b][i] as usize]; }
            mul[a][b] = idx(v, &p);
        }}
        for a in 0..24 { for b in 0..24 { if mul[a][b] == 0 { inv[a] = b as u8; } } }
        S4 { p, mul, inv }
    }
    pub fn ap(&self, a: u8, i: usize) -> usize { self.p[a as usize][i] as usize }
}

// ブロック: [s(0), s(1), s(2), s(3), s(4)]、s(0) = id に正規化したもの
pub type Block = [u8; 5];

// ブロックの長さ h(= |P/U|)。位数 20 の本番は 5。対照・検算で 2, 3, 4。
pub static HH: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(5);
#[inline] pub fn hh() -> usize { HH.load(std::sync::atomic::Ordering::Relaxed) }
pub fn nstates() -> usize { 24usize.pow(hh() as u32 - 1) }
pub fn target() -> u128 {
    let h = hh() as u128;
    let mut t = 0u128;
    for u in 1..=hh() / 2 { for e in 0..16 { t |= h << (4 * ((u - 1) * 16 + e)); } }
    t
}

pub fn block_from_index(x: usize) -> Block {
    let mut b = [0u8; 5];
    let mut y = x;
    for k in 1..hh() { b[k] = (y % 24) as u8; y /= 24; }
    b
}
pub fn block_index(b: &Block) -> usize {
    let mut x = 0usize;
    for k in (1..hh()).rev() { x = x * 24 + b[k] as usize; }
    x
}

// 鍵: A_u[i][i'] = #{k : s(k)(i) = s(k-u)(i')}、u = 1, 2。4 ビットずつ u128 に詰める。
pub fn key(g: &S4, b: &Block) -> u128 {
    let mut k: u128 = 0;
    let h = hh();
    for u in 1..=h / 2 {
        for i in 0..4 { for j in 0..4 {
            let mut c = 0u128;
            for t in 0..h {
                if g.ap(b[t], i) == g.ap(b[(t + h - u) % h], j) { c += 1; }
            }
            k |= c << (4 * ((u - 1) * 16 + i * 4 + j));
        }}
    }
    k
}

pub const NIB2: u128 = 0x2222_2222_2222_2222_2222_2222_2222_2222;
pub const NIB8: u128 = 0x8888_8888_8888_8888_8888_8888_8888_8888;
pub const TARGET: u128 = 0x5555_5555_5555_5555_5555_5555_5555_5555;
// 各成分 ≤ 5 か(各成分 ≤ 13 を前提)
#[inline] pub fn le5(x: u128) -> bool { ((x + NIB2) & NIB8) == 0 }
pub fn units() -> Vec<usize> { let h = hh(); (1..h).filter(|&r| gcd(r, h) == 1).collect() }
fn gcd(a: usize, b: usize) -> usize { if b == 0 { a } else { gcd(b, a % b) } }

// 正規化: s(0) = id にする(左から s(0)^{-1})
pub fn renorm(g: &S4, s: [u8; 5]) -> Block {
    let l = g.inv[s[0] as usize];
    let mut o = [0u8; 5];
    for k in 0..hh() { o[k] = g.mul[l as usize][s[k] as usize]; }
    o
}
// ずらし t: s'(k) = s(k+t)、再正規化
pub fn shift(g: &S4, b: &Block, t: usize) -> Block {
    let mut s = [0u8; 5];
    let h = hh();
    for k in 0..h { s[k] = b[(k + t) % h]; }
    renorm(g, s)
}
// 点類の付け替え ρ: s'(k) = s(k)∘ρ、再正規化(= ρ^{-1} s(k) ρ)
pub fn conj(g: &S4, b: &Block, rho: u8) -> Block {
    let mut s = [0u8; 5];
    for k in 0..hh() { s[k] = g.mul[b[k] as usize][rho as usize]; }
    renorm(g, s)
}
// k ↦ r k
pub fn rmul(b: &Block, r: usize) -> Block {
    let mut s = [0u8; 5];
    let h = hh();
    for k in 0..h { s[k] = b[(r * k) % h]; }
    s
}
// ずらしの類の代表: 5 個のずらしの block_index の最小
pub fn shift_rep(g: &S4, b: &Block) -> usize {
    (0..hh()).map(|t| block_index(&shift(g, b, t))).min().unwrap()
}
