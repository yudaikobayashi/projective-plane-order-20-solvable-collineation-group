// t31r -- independent re-check of T31 (type (3,1) Z5^2 in a plane of order 20).
// Written from the mathematical description only (own derivation; see notes/t31.md, section 7).
//
// Points of n_0: p = 5r + x  (r = U-orbit class 0..3, x = U-coordinate in Z5).
// Walk of a line L not through c: G_L(s) = n_0 ∩ v^s L, s in Z5  ([u8; 5]).
// Items (PO): for d in {1,2}, the U-orbit of the ordered pair (G(s), G(s+d)) = (d, r, r', x' - x): 160 items,
// each must be covered exactly once by the 16 walks x 5 positions.
// S block (lines through R_0, stabiliser U): at each s the 4 classes are distinct; in type (3,1) every walk
// has the shape (a,a,b,c,b) up to rotation (exactly one coincidence at distance 1 and one at distance 2).
// M block with twist c (stabiliser <u^c v>): the 20 twisted points G(s) + c s (x-coordinate) are distinct.
use std::collections::{HashMap, HashSet};
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Write};
use std::time::Instant;

#[inline]
fn cls(p: u8) -> u8 { p / 5 }
#[inline]
fn xc(p: u8) -> u8 { p % 5 }
#[inline]
fn pt(r: u8, x: u8) -> u8 { r * 5 + (x % 5) }
#[inline]
fn item(d: usize, p: u8, q: u8) -> usize {
    (d - 1) * 80 + (cls(p) as usize) * 20 + (cls(q) as usize) * 5 + (((xc(q) + 5 - xc(p)) % 5) as usize)
}

#[derive(Clone, Copy, Default, PartialEq, Eq, Hash, Debug)]
struct M([u64; 3]);
impl M {
    #[inline]
    fn get(&self, i: usize) -> bool { (self.0[i >> 6] >> (i & 63)) & 1 == 1 }
    #[inline]
    fn set(&mut self, i: usize) { self.0[i >> 6] |= 1u64 << (i & 63); }
    #[inline]
    fn clr(&mut self, i: usize) { self.0[i >> 6] &= !(1u64 << (i & 63)); }
    fn count(&self) -> u32 { self.0.iter().map(|x| x.count_ones()).sum() }
}

fn walk_items(w: &[u8; 5]) -> [usize; 10] {
    let mut r = [0; 10];
    for s in 0..5 {
        r[2 * s] = item(1, w[s], w[(s + 1) % 5]);
        r[2 * s + 1] = item(2, w[s], w[(s + 2) % 5]);
    }
    r
}

fn perms4() -> Vec<[u8; 4]> {
    let mut v = Vec::new();
    for a in 0..4u8 {
        for b in 0..4u8 {
            for c in 0..4u8 {
                for d in 0..4u8 {
                    let s = [a, b, c, d];
                    let mut m = 0u8;
                    for &t in &s { m |= 1 << t; }
                    if m == 15 { v.push(s); }
                }
            }
        }
    }
    v
}

type Blk = [[u8; 5]; 4];

// shift normal form (per-walk shift e_j and per-class shift c_r), walks ordered by their class at s = 0
fn normalize(h: &Blk) -> u128 {
    let mut comp = [0u8, 1, 2, 3, 4, 5, 6, 7];
    let mut pot = [0u8; 8];
    let mut code: u128 = 0;
    for s in 0..5 {
        for j in 0..4 {
            let p = h[j][s];
            let r = cls(p) as usize;
            let x = xc(p);
            let a = j;
            let b = 4 + r;
            if comp[a] != comp[b] {
                let k = (x + pot[a] + pot[b]) % 5;
                let cb = comp[b];
                let ca = comp[a];
                for n in 0..8 {
                    if comp[n] == cb {
                        if n < 4 { pot[n] = (pot[n] + k) % 5; } else { pot[n] = (pot[n] + 5 - k) % 5; }
                        comp[n] = ca;
                    }
                }
            }
            let xn = (x + pot[a] + pot[b]) % 5;
            code = (code << 5) | (pt(r as u8, xn) as u128);
        }
    }
    code
}

fn decode(code: u128) -> Blk {
    let mut g = [[0u8; 5]; 4];
    for e in 0..20 {
        let s = e / 4;
        let j = e % 4;
        g[j][s] = ((code >> (5 * (19 - e))) & 31) as u8;
    }
    g
}

fn canon(g: &Blk, perms: &[[u8; 4]]) -> u128 {
    let mut best = u128::MAX;
    for kv in 1..5usize {
        for t in 0..5usize {
            for j in 0..4 {
                if g[j][t] != g[j][(t + kv) % 5] { continue; }
                let r0 = cls(g[j][t]);
                for pi in perms {
                    if pi[r0 as usize] != 0 { continue; }
                    for ku in 1..5u8 {
                        let mut hh = [[0u8; 5]; 4];
                        for jj in 0..4 {
                            let ni = pi[cls(g[jj][t]) as usize] as usize;
                            for s in 0..5 {
                                let q = g[jj][(kv * s + t) % 5];
                                hh[ni][s] = pt(pi[cls(q) as usize], (ku * xc(q)) % 5);
                            }
                        }
                        let c = normalize(&hh);
                        if c < best { best = c; }
                    }
                }
            }
        }
    }
    best
}

fn transpose(g: &Blk) -> Blk {
    let mut t = [[0u8; 5]; 4];
    for s in 0..5 {
        for j in 0..4 {
            let p = g[j][s];
            t[cls(p) as usize][s] = pt(j as u8, xc(p));
        }
    }
    t
}

// full check of an S block of type (3,1) from the definitions
fn check_s31(g: &Blk) -> Result<(), String> {
    for s in 0..5 {
        let mut m = 0u8;
        for j in 0..4 { m |= 1 << cls(g[j][s]); }
        if m != 15 { return Err(format!("(S) fails at s={}", s)); }
    }
    for j in 0..4 {
        let mut c1 = 0;
        let mut c2 = 0;
        for s in 0..5 {
            if g[j][s] == g[j][(s + 1) % 5] { c1 += 1; }
            if g[j][s] == g[j][(s + 2) % 5] { c2 += 1; }
        }
        if c1 != 1 || c2 != 1 { return Err(format!("walk {} coincidences {} {}", j, c1, c2)); }
    }
    let mut cnt = vec![0u8; 160];
    for j in 0..4 { for it in walk_items(&g[j]) { cnt[it] += 1; } }
    if cnt.iter().any(|&c| c > 1) { return Err("PO repeated".into()); }
    for r in 0..4u8 { for d in 1..3 { if cnt[item(d, pt(r, 0), pt(r, 0))] != 1 { return Err("coincidence item".into()); } } }
    Ok(())
}

fn lemma_a_ok(g: &Blk) -> bool {
    (0..4).all(|j| (1..5).any(|s| cls(g[j][s]) != cls(g[j][0])))
}

// A_00 = class-count matrix; returns true if the walk/class graph is disconnected (2+2 block diagonal)
fn disconnected(g: &Blk) -> bool {
    let mut comp = [0u8, 1, 2, 3, 4, 5, 6, 7];
    for j in 0..4 {
        for s in 0..5 {
            let a = comp[j];
            let b = comp[4 + cls(g[j][s]) as usize];
            if a != b { for n in 0..8 { if comp[n] == b { comp[n] = a; } } }
        }
    }
    (1..8).any(|n| comp[n] != comp[0])
}

fn partner(o: usize, s: usize) -> Option<usize> {
    match (s + 5 - o) % 5 {
        0 => Some((o + 1) % 5),
        1 => Some(o),
        2 => Some((o + 4) % 5),
        4 => Some((o + 2) % 5),
        _ => None,
    }
}

struct Enum {
    o: [usize; 4],
    g: Blk,
    m: M,
    perms: Vec<[u8; 4]>,
    set: HashMap<u128, bool>,
    raw: u64,
    nodes: u64,
}

impl Enum {
    fn rec(&mut self, e: usize, comp: [u8; 8], colmask: u8) {
        self.nodes += 1;
        if e == 20 {
            self.raw += 1;
            let g = self.g;
            check_s31(&g).expect("enumerated block fails check");
            let c = canon(&g, &self.perms);
            let ok = lemma_a_ok(&g);
            self.set.insert(c, ok);
            return;
        }
        let s = e / 4;
        let j = e % 4;
        let colmask = if j == 0 { 0 } else { colmask };
        let mut cands: Vec<(u8, [u8; 8])> = Vec::new();
        let forced = match partner(self.o[j], s) { Some(sp) if sp < s => Some(sp), _ => None };
        if let Some(sp) = forced {
            let p = self.g[j][sp];
            if colmask >> cls(p) & 1 == 0 { cands.push((p, comp)); }
        } else {
            for r in 0..4u8 {
                if s == 0 && r as usize != j { continue; }
                if colmask >> r & 1 == 1 { continue; }
                if comp[j] == comp[4 + r as usize] {
                    for x in 0..5u8 { cands.push((pt(r, x), comp)); }
                } else {
                    let mut c2 = comp;
                    let a = c2[j];
                    let b = c2[4 + r as usize];
                    for n in 0..8 { if c2[n] == b { c2[n] = a; } }
                    cands.push((pt(r, 0), c2));
                }
            }
        }
        for (p, c2) in cands {
            if forced.is_none() && (0..s).any(|t| self.g[j][t] == p) { continue; }
            self.g[j][s] = p;
            // new items: pairs (a, b = a + d) with both positions <= s and max(a, b) = s
            let mut added: [usize; 6] = [0; 6];
            let mut na = 0;
            let mut ok = true;
            'outer: for a in 0..=s {
                for d in 1..3usize {
                    let b = (a + d) % 5;
                    if b > s || a.max(b) != s { continue; }
                    let it = item(d, self.g[j][a], self.g[j][b]);
                    if self.m.get(it) { ok = false; break 'outer; }
                    self.m.set(it);
                    added[na] = it;
                    na += 1;
                }
            }
            if ok { self.rec(e + 1, c2, colmask | (1 << cls(p))); }
            for k in 0..na { self.m.clr(added[k]); }
        }
    }
}

fn blk_str(g: &Blk) -> String {
    let mut v = Vec::new();
    for j in 0..4 { for s in 0..5 { v.push(g[j][s].to_string()); } }
    v.join(" ")
}

fn parse_blk(f: &[&str]) -> Blk {
    let mut g = [[0u8; 5]; 4];
    for j in 0..4 { for s in 0..5 { g[j][s] = f[5 * j + s].parse().unwrap(); } }
    g
}

fn cmd_d00(out: &str) {
    let t0 = Instant::now();
    let perms = perms4();
    let mut en = Enum { o: [0; 4], g: [[0; 5]; 4], m: M::default(), perms, set: HashMap::new(), raw: 0, nodes: 0 };
    for o1 in 0..5 {
        for o2 in 0..5 {
            for o3 in 0..5 {
                en.o = [0, o1, o2, o3];
                en.rec(0, [0, 1, 2, 3, 4, 5, 6, 7], 0);
            }
        }
        eprintln!("o1={} raw={} classes={} t={:.0}s", o1, en.raw, en.set.len(), t0.elapsed().as_secs_f64());
    }
    let mut keys: Vec<(u128, bool)> = en.set.iter().map(|(&k, &v)| (k, v)).collect();
    keys.sort();
    let idx: HashMap<u128, usize> = keys.iter().enumerate().map(|(i, &(k, _))| (k, i)).collect();
    let mut f = File::create(out).unwrap();
    let (mut na, mut nd, mut nself, mut nt_missing) = (0, 0, 0, 0);
    let (mut nd_a, mut nself_a) = (0, 0);
    for (i, &(k, ok)) in keys.iter().enumerate() {
        let g = decode(k);
        check_s31(&g).unwrap();
        let tg = transpose(&g);
        let tc = canon(&tg, &en.perms);
        let ti = match idx.get(&tc) { Some(&t) => t as i64, None => { nt_missing += 1; -1 } };
        let dead = disconnected(&g);
        if ok { na += 1; if dead { nd_a += 1; } if ti == i as i64 { nself_a += 1; } }
        if dead { nd += 1; }
        if ti == i as i64 { nself += 1; }
        writeln!(f, "{} {} {} {} {}", i, if ok { 1 } else { 0 }, if dead { 1 } else { 0 }, ti, blk_str(&g)).unwrap();
    }
    println!("raw normalised blocks {}  nodes {}  classes {}  (Lemma A ok {})  disconnected {} (with Lemma A {})  self-transpose {} (with Lemma A {})  transpose not found {}  t {:.0}s",
        en.raw, en.nodes, keys.len(), na, nd, nd_a, nself, nself_a, nt_missing, t0.elapsed().as_secs_f64());
}

// ---------------------------------------------------------------- completion
#[derive(Clone)]
struct Cand {
    w: [u8; 5],
    it: [usize; 10],
    tw: u8, // bit c set if valid in a block of twist c
}

fn rot_canon(w: &[u8; 5]) -> [u8; 5] {
    let mut best = [255u8; 5];
    for t in 0..5 {
        let x0 = xc(w[t]);
        let mut r = [0u8; 5];
        for s in 0..5 { let q = w[(s + t) % 5]; r[s] = pt(cls(q), xc(q) + 5 - x0); }
        if r < best { best = r; }
    }
    best
}

fn twisted(w: &[u8; 5], c: u8) -> [u8; 5] {
    let mut r = [0u8; 5];
    for s in 0..5 { r[s] = pt(cls(w[s]), xc(w[s]) + c * s as u8); }
    r
}

fn tw_valid(w: &[u8; 5], c: u8) -> bool {
    let t = twisted(w, c);
    let mut m = 0u32;
    for &p in &t { if m >> p & 1 == 1 { return false; } m |= 1 << p; }
    true
}

fn gen_cands(cov: &M, twmask: u8) -> Vec<Cand> {
    let mut out = Vec::new();
    let mut w = [0u8; 5];
    fn rec(s: usize, w: &mut [u8; 5], m: &mut M, cov: &M, twmask: u8, out: &mut Vec<Cand>) {
        if s == 5 {
            if rot_canon(w) != *w { return; }
            let mut tw = 0u8;
            for c in 0..5u8 { if twmask >> c & 1 == 1 && tw_valid(w, c) { tw |= 1 << c; } }
            if tw == 0 { return; }
            out.push(Cand { w: *w, it: walk_items(w), tw });
            return;
        }
        let range: Vec<u8> = if s == 0 { (0..4).map(|r| pt(r, 0)).collect() } else { (0..20).collect() };
        for p in range {
            w[s] = p;
            let mut added = [0usize; 6];
            let mut na = 0;
            let mut ok = true;
            'o: for a in 0..=s {
                for d in 1..3usize {
                    let b = (a + d) % 5;
                    if b > s || a.max(b) != s { continue; }
                    let it = item(d, w[a], w[b]);
                    if cov.get(it) || m.get(it) { ok = false; break 'o; }
                    m.set(it);
                    added[na] = it;
                    na += 1;
                }
            }
            if ok { rec(s + 1, w, m, cov, twmask, out); }
            for k in 0..na { m.clr(added[k]); }
        }
    }
    let mut m = M::default();
    rec(0, &mut w, &mut m, cov, twmask, &mut out);
    out
}

// Dancing links (Knuth's Algorithm X)
struct Dlx {
    l: Vec<usize>, r: Vec<usize>, u: Vec<usize>, d: Vec<usize>,
    col: Vec<usize>, row: Vec<usize>, size: Vec<usize>,
    sol: Vec<usize>, sols: Vec<Vec<usize>>, nodes: u64, max_sols: usize,
}
impl Dlx {
    fn new(nitems: usize, rows: &[Vec<usize>]) -> Dlx {
        let n = nitems + 1;
        let mut x = Dlx { l: vec![0; n], r: vec![0; n], u: (0..n).collect(), d: (0..n).collect(), col: (0..n).collect(),
            row: vec![usize::MAX; n], size: vec![0; n], sol: vec![], sols: vec![], nodes: 0, max_sols: usize::MAX };
        for i in 0..n { x.l[i] = if i == 0 { nitems } else { i - 1 }; x.r[i] = if i == nitems { 0 } else { i + 1 }; }
        for (ri, items) in rows.iter().enumerate() {
            let first = x.l.len();
            for (k, &it) in items.iter().enumerate() {
                let c = it + 1;
                let id = x.l.len();
                x.l.push(if k == 0 { id } else { id - 1 });
                x.r.push(first);
                if k > 0 { x.r[id - 1] = id; }
                x.l[first] = id;
                let up = x.u[c];
                x.u.push(up); x.d.push(c); x.d[up] = id; x.u[c] = id;
                x.col.push(c); x.row.push(ri); x.size[c] += 1;
            }
        }
        x
    }
    fn cover(&mut self, c: usize) {
        let (lc, rc) = (self.l[c], self.r[c]);
        self.r[lc] = rc; self.l[rc] = lc;
        let mut i = self.d[c];
        while i != c {
            let mut j = self.r[i];
            while j != i {
                let (uj, dj) = (self.u[j], self.d[j]);
                self.d[uj] = dj; self.u[dj] = uj; self.size[self.col[j]] -= 1;
                j = self.r[j];
            }
            i = self.d[i];
        }
    }
    fn uncover(&mut self, c: usize) {
        let mut i = self.u[c];
        while i != c {
            let mut j = self.l[i];
            while j != i {
                let (uj, dj) = (self.u[j], self.d[j]);
                self.d[uj] = j; self.u[dj] = j; self.size[self.col[j]] += 1;
                j = self.l[j];
            }
            i = self.u[i];
        }
        let (lc, rc) = (self.l[c], self.r[c]);
        self.r[lc] = c; self.l[rc] = c;
    }
    fn search(&mut self) {
        if self.sols.len() >= self.max_sols { return; }
        if self.r[0] == 0 { self.sols.push(self.sol.clone()); return; }
        let mut c = self.r[0];
        let mut best = usize::MAX;
        let mut j = self.r[0];
        while j != 0 { if self.size[j] < best { best = self.size[j]; c = j; } j = self.r[j]; }
        if best == 0 { return; }
        self.cover(c);
        let mut rr = self.d[c];
        while rr != c {
            self.nodes += 1;
            self.sol.push(self.row[rr]);
            let mut j = self.r[rr];
            while j != rr { self.cover(self.col[j]); j = self.r[j]; }
            self.search();
            let mut j = self.l[rr];
            while j != rr { self.uncover(self.col[j]); j = self.l[j]; }
            self.sol.pop();
            rr = self.d[rr];
        }
        self.uncover(c);
    }
}

// ---- bitset exact cover (same item rule as the DLX: first item of minimal count; options in increasing order)
struct Bx { w: usize, item_opts: Vec<Vec<u64>>, conf: Vec<Vec<u64>>, opt_items: Vec<u128>, nodes: u64, sols: Vec<Vec<usize>>, budget: u64, aborted: bool }
impl Bx {
    fn new(nitems: usize, rows: &[Vec<usize>]) -> Bx {
        let n = rows.len();
        let w = (n + 63) / 64;
        let mut item_opts = vec![vec![0u64; w]; nitems];
        let mut opt_items = vec![0u128; n];
        for (o, r) in rows.iter().enumerate() { for &i in r { item_opts[i][o >> 6] |= 1 << (o & 63); opt_items[o] |= 1u128 << i; } }
        let mut conf = vec![vec![0u64; w]; n];
        for (o, r) in rows.iter().enumerate() { for &i in r { for k in 0..w { conf[o][k] |= item_opts[i][k]; } } }
        Bx { w, item_opts, conf, opt_items, nodes: 0, sols: vec![], budget: u64::MAX, aborted: false }
    }
    fn search(&mut self, alive: &[u64], covered: u128, full: u128, sol: &mut Vec<usize>) {
        if self.nodes > self.budget { self.aborted = true; return; }
        if covered == full { self.sols.push(sol.clone()); return; }
        let mut best = u32::MAX;
        let mut bi = 0;
        let mut rest = full & !covered;
        while rest != 0 {
            let i = rest.trailing_zeros() as usize;
            rest &= rest - 1;
            let io = &self.item_opts[i];
            let mut c = 0u32;
            for k in 0..self.w { c += (alive[k] & io[k]).count_ones(); }
            if c < best { best = c; bi = i; if c == 0 { return; } }
        }
        let mut na = vec![0u64; self.w];
        for k in 0..self.w {
            let mut m = alive[k] & self.item_opts[bi][k];
            while m != 0 {
                let o = k * 64 + m.trailing_zeros() as usize;
                m &= m - 1;
                self.nodes += 1;
                let cf = &self.conf[o];
                for t in 0..self.w { na[t] = alive[t] & !cf[t]; }
                sol.push(o);
                let oi = self.opt_items[o];
                self.search(&na, covered | oi, full, sol);
                sol.pop();
                if self.aborted { return; }
            }
        }
    }
}

// incremental counts (same item rule and option order as Bx and the DLX, so the node counts must agree)
struct Bc<'a> { bx: &'a Bx, items: Vec<Vec<usize>>, alive: Vec<u64>, cnt: Vec<u32>, nodes: u64, nsols: usize }
impl<'a> Bc<'a> {
    fn search(&mut self, covered: u128, full: u128) {
        if covered == full { self.nsols += 1; return; }
        let mut best = u32::MAX;
        let mut bi = 0;
        let mut rest = full & !covered;
        while rest != 0 {
            let i = rest.trailing_zeros() as usize;
            rest &= rest - 1;
            let c = self.cnt[i];
            if c < best { best = c; bi = i; if c == 0 { return; } }
        }
        let w = self.bx.w;
        let mut opts = Vec::with_capacity(best as usize);
        for k in 0..w {
            let mut m = self.alive[k] & self.bx.item_opts[bi][k];
            while m != 0 { opts.push(k * 64 + m.trailing_zeros() as usize); m &= m - 1; }
        }
        let mut removed: Vec<usize> = Vec::new();
        for &o in &opts {
            self.nodes += 1;
            removed.clear();
            for k in 0..w {
                let mut m = self.alive[k] & self.bx.conf[o][k];
                self.alive[k] &= !m;
                while m != 0 { removed.push(k * 64 + m.trailing_zeros() as usize); m &= m - 1; }
            }
            for &q in &removed { for &i in &self.items[q] { self.cnt[i] -= 1; } }
            let oi = self.bx.opt_items[o];
            self.search(covered | oi, full);
            for &q in &removed { for &i in &self.items[q] { self.cnt[i] += 1; } self.alive[q >> 6] |= 1 << (q & 63); }
        }
    }
}

fn stage_a_cnt(sw: &Blk, twists: &[u8; 3]) -> (usize, usize, u64) {
    let mut cov = M::default();
    for j in 0..4 { for it in walk_items(&sw[j]) { assert!(!cov.get(it)); cov.set(it); } }
    let mut twmask = 0u8;
    for &c in twists { twmask |= 1 << c; }
    let cands = gen_cands(&cov, twmask);
    let mut map = vec![usize::MAX; 160];
    let mut k = 0;
    for i in 0..160 { if !cov.get(i) { map[i] = k; k += 1; } }
    let rows: Vec<Vec<usize>> = cands.iter().map(|c| c.it.iter().map(|&i| map[i]).collect()).collect();
    let bx = Bx::new(120, &rows);
    let mut alive = vec![0u64; bx.w];
    for o in 0..rows.len() { alive[o >> 6] |= 1 << (o & 63); }
    let mut cnt = vec![0u32; 120];
    for r in &rows { for &i in r { cnt[i] += 1; } }
    let mut bc = Bc { bx: &bx, items: rows.clone(), alive, cnt, nodes: 0, nsols: 0 };
    bc.search(0, (1u128 << 120) - 1);
    (cands.len(), bc.nsols, bc.nodes)
}

// bitset exact cover with re-compaction of the alive options (same item rule and option order as Bx and the DLX)
struct Lvl { w: usize, item_opts: Vec<u64>, conf: Vec<u64>, opt_items: Vec<u128> } // item_opts[i*w..], conf[o*w..]
fn build_lvl(rows_items: &[u128]) -> Lvl {
    let n = rows_items.len();
    let w = (n + 63) / 64;
    let mut item_opts = vec![0u64; 120 * w];
    for (o, &m) in rows_items.iter().enumerate() {
        let mut mm = m;
        while mm != 0 { let i = mm.trailing_zeros() as usize; mm &= mm - 1; item_opts[i * w + (o >> 6)] |= 1 << (o & 63); }
    }
    let mut conf = vec![0u64; n * w];
    for (o, &m) in rows_items.iter().enumerate() {
        let mut mm = m;
        while mm != 0 { let i = mm.trailing_zeros() as usize; mm &= mm - 1; for k in 0..w { conf[o * w + k] |= item_opts[i * w + k]; } }
    }
    Lvl { w, item_opts, conf, opt_items: rows_items.to_vec() }
}
struct Cx { nodes: u64, nsols: usize, budget: u64, aborted: bool }
fn search_c(lv: &Lvl, alive: &[u64], covered: u128, full: u128, cx: &mut Cx) {
    if cx.nodes > cx.budget { cx.aborted = true; return; }
    if covered == full { cx.nsols += 1; return; }
    let w = lv.w;
    let nalive: u32 = alive.iter().map(|x| x.count_ones()).sum();
    if w > 2 && (nalive as usize) * 8 < w * 64 {
        // compact: keep the alive options in increasing order
        let mut ri = Vec::with_capacity(nalive as usize);
        for k in 0..w { let mut m = alive[k]; while m != 0 { let o = k * 64 + m.trailing_zeros() as usize; m &= m - 1; ri.push(lv.opt_items[o]); } }
        let nl = build_lvl(&ri);
        let mut a2 = vec![0u64; nl.w];
        for o in 0..ri.len() { a2[o >> 6] |= 1 << (o & 63); }
        search_c(&nl, &a2, covered, full, cx);
        return;
    }
    let mut best = u32::MAX;
    let mut bi = 0;
    let mut rest = full & !covered;
    while rest != 0 {
        let i = rest.trailing_zeros() as usize;
        rest &= rest - 1;
        let io = &lv.item_opts[i * w..(i + 1) * w];
        let mut c = 0u32;
        for k in 0..w { c += (alive[k] & io[k]).count_ones(); }
        if c < best { best = c; bi = i; if c == 0 { return; } }
    }
    let mut na = vec![0u64; w];
    for k in 0..w {
        let mut m = alive[k] & lv.item_opts[bi * w + k];
        while m != 0 {
            let o = k * 64 + m.trailing_zeros() as usize;
            m &= m - 1;
            cx.nodes += 1;
            let cf = &lv.conf[o * w..(o + 1) * w];
            for t in 0..w { na[t] = alive[t] & !cf[t]; }
            search_c(lv, &na, covered | lv.opt_items[o], full, cx);
            if cx.aborted { return; }
        }
    }
}

fn stage_a_compact(sw: &Blk, twists: &[u8; 3], budget: u64) -> (usize, usize, u64, bool) {
    let mut cov = M::default();
    for j in 0..4 { for it in walk_items(&sw[j]) { assert!(!cov.get(it)); cov.set(it); } }
    let mut twmask = 0u8;
    for &c in twists { twmask |= 1 << c; }
    let cands = gen_cands(&cov, twmask);
    let mut map = vec![usize::MAX; 160];
    let mut k = 0;
    for i in 0..160 { if !cov.get(i) { map[i] = k; k += 1; } }
    let ri: Vec<u128> = cands.iter().map(|c| { let mut m = 0u128; for &i in &c.it { m |= 1u128 << map[i]; } m }).collect();
    let lv = build_lvl(&ri);
    let mut alive = vec![0u64; lv.w];
    for o in 0..ri.len() { alive[o >> 6] |= 1 << (o & 63); }
    let mut cx = Cx { nodes: 0, nsols: 0, budget, aborted: false };
    search_c(&lv, &alive, 0, (1u128 << 120) - 1, &mut cx);
    (cands.len(), cx.nsols, cx.nodes, cx.aborted)
}

fn stage_a_bits(sw: &Blk, twists: &[u8; 3]) -> (usize, usize, u64) { let r = stage_a_bits_b(sw, twists, u64::MAX); (r.0, r.1, r.2) }
fn stage_a_bits_b(sw: &Blk, twists: &[u8; 3], budget: u64) -> (usize, usize, u64, bool) {
    let mut cov = M::default();
    for j in 0..4 { for it in walk_items(&sw[j]) { assert!(!cov.get(it)); cov.set(it); } }
    let mut twmask = 0u8;
    for &c in twists { twmask |= 1 << c; }
    let cands = gen_cands(&cov, twmask);
    let mut map = vec![usize::MAX; 160];
    let mut k = 0;
    for i in 0..160 { if !cov.get(i) { map[i] = k; k += 1; } }
    let rows: Vec<Vec<usize>> = cands.iter().map(|c| c.it.iter().map(|&i| map[i]).collect()).collect();
    let mut bx = Bx::new(120, &rows);
    bx.budget = budget;
    let mut alive = vec![0u64; bx.w];
    for o in 0..rows.len() { alive[o >> 6] |= 1 << (o & 63); }
    let full: u128 = (1u128 << 120) - 1;
    let mut sol = Vec::new();
    bx.search(&alive, 0, full, &mut sol);
    (cands.len(), bx.sols.len(), bx.nodes, bx.aborted)
}

// ---- search with simultaneous block feasibility (stage A and stage B interleaved)
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct St { m: [u32; 3], n: [u8; 3], asg: [[(u16, u8); 4]; 3] }
struct BCtx { tm: Vec<[[u32; 5]; 5]>, tw: Vec<u8>, twists: [u8; 3] } // tm[cand][c][k] twisted point mask

fn extend(states: &[St], ci: usize, ctx: &BCtx) -> Vec<St> {
    let mut out: Vec<St> = Vec::new();
    let mut seen: HashSet<([u32; 3], [u8; 3])> = HashSet::new();
    for st in states {
        for b in 0..3 {
            let c = ctx.twists[b] as usize;
            if st.n[b] == 4 || ctx.tw[ci] >> c & 1 == 0 { continue; }
            if st.n[b] == 0 {
                // gauge: a new block is the first empty block of its twist, and its first walk has shift 0
                if (0..b).any(|b2| st.n[b2] == 0 && ctx.twists[b2] == ctx.twists[b]) { continue; }
            }
            let ks: &[u8] = if st.n[b] == 0 { &[0] } else { &[0, 1, 2, 3, 4] };
            for &k in ks {
                let m = ctx.tm[ci][c][k as usize];
                if st.m[b] & m != 0 { continue; }
                let mut s2 = *st;
                s2.m[b] |= m;
                s2.asg[b][s2.n[b] as usize] = (ci as u16, k);
                s2.n[b] += 1;
                // key: blocks of equal twist sorted
                let mut key = (s2.m, s2.n);
                for b1 in 0..3 { for b2 in b1 + 1..3 {
                    if ctx.twists[b1] == ctx.twists[b2] && (key.1[b1], key.0[b1]) > (key.1[b2], key.0[b2]) {
                        key.0.swap(b1, b2); key.1.swap(b1, b2);
                    }
                }}
                if seen.insert(key) { out.push(s2); }
            }
        }
    }
    out
}

impl Dlx {
    fn search_b(&mut self, states: Vec<St>, ctx: &BCtx, found: &mut Vec<St>, maxst: &mut usize) {
        if states.len() > *maxst { *maxst = states.len(); }
        if self.r[0] == 0 {
            for st in &states { if st.n == [4, 4, 4] { found.push(*st); } }
            self.sols.push(self.sol.clone());
            return;
        }
        let mut c = self.r[0];
        let mut best = usize::MAX;
        let mut j = self.r[0];
        while j != 0 { if self.size[j] < best { best = self.size[j]; c = j; } j = self.r[j]; }
        if best == 0 { return; }
        self.cover(c);
        let mut rr = self.d[c];
        while rr != c {
            self.nodes += 1;
            let ns = extend(&states, self.row[rr], ctx);
            if !ns.is_empty() {
                self.sol.push(self.row[rr]);
                let mut j = self.r[rr];
                while j != rr { self.cover(self.col[j]); j = self.r[j]; }
                self.search_b(ns, ctx, found, maxst);
                let mut j = self.l[rr];
                while j != rr { self.uncover(self.col[j]); j = self.l[j]; }
                self.sol.pop();
            }
            rr = self.d[rr];
        }
        self.uncover(c);
    }
}

// stage B: split 12 walk classes into blocks with the given twists, with one shift per walk
fn stage_b(cands: &[Cand], sel: &[usize], twists: &[u8; 3], found: &mut Vec<[[([u8; 5], u8); 4]; 3]>) -> u64 {
    fn tmask(w: &[u8; 5], c: u8, k: u8) -> u32 {
        let mut m = 0u32;
        for s in 0..5 { m |= 1 << pt(cls(w[s]), xc(w[s]) + c * s as u8 + k); }
        m
    }
    fn rec(b: usize, rem: Vec<usize>, cands: &[Cand], twists: &[u8; 3], cur: &mut Vec<[([u8; 5], u8); 4]>, found: &mut Vec<[[([u8; 5], u8); 4]; 3]>) -> u64 {
        if b == 3 {
            found.push([cur[0], cur[1], cur[2]]);
            return 1;
        }
        let c = twists[b];
        let ok: Vec<usize> = rem.iter().cloned().filter(|&i| cands[i].tw >> c & 1 == 1).collect();
        let mut total = 0;
        let n = ok.len();
        for a in 0..n { for bb in a + 1..n { for cc in bb + 1..n { for dd in cc + 1..n {
            let q = [ok[a], ok[bb], ok[cc], ok[dd]];
            let m0 = tmask(&cands[q[0]].w, c, 0);
            for k1 in 0..5 { let m1 = tmask(&cands[q[1]].w, c, k1); if m0 & m1 != 0 { continue; }
            for k2 in 0..5 { let m2 = tmask(&cands[q[2]].w, c, k2); if (m0 | m1) & m2 != 0 { continue; }
            for k3 in 0..5 { let m3 = tmask(&cands[q[3]].w, c, k3); if (m0 | m1 | m2) & m3 != 0 { continue; }
                let blk = [(cands[q[0]].w, 0u8), (cands[q[1]].w, k1), (cands[q[2]].w, k2), (cands[q[3]].w, k3)];
                let rem2: Vec<usize> = rem.iter().cloned().filter(|i| !q.contains(i)).collect();
                cur.push(blk);
                total += rec(b + 1, rem2, cands, twists, cur, found);
                cur.pop();
            }}}
        }}}}
        total
    }
    let mut cur = Vec::new();
    rec(0, sel.to_vec(), cands, twists, &mut cur, found)
}

fn shift(w: &[u8; 5], k: u8) -> [u8; 5] {
    let mut r = [0u8; 5];
    for s in 0..5 { r[s] = pt(cls(w[s]), xc(w[s]) + k); }
    r
}

// full check of a thick row (16 walks, block 0 = S block) from the definitions
fn check_row(walks: &[[u8; 5]; 16], twists: &[u8; 3]) -> Result<(), String> {
    for s in 0..5 {
        let mut m = 0u8;
        for j in 0..4 { m |= 1 << cls(walks[j][s]); }
        if m != 15 { return Err("(S)".into()); }
    }
    for b in 0..3 {
        let mut m = 0u32;
        for j in 0..4 { for s in 0..5 {
            let w = walks[4 + 4 * b + j][s];
            let p = pt(cls(w), xc(w) + twists[b] * s as u8);
            if m >> p & 1 == 1 { return Err(format!("(M) block {}", b + 1)); }
            m |= 1 << p;
        }}
    }
    // (PO) for all d = 1..4 by counting lines through pairs of points directly
    for d in 1..5usize {
        let mut cnt = HashMap::new();
        for w in walks.iter() { for s in 0..5 {
            let (p, q) = (w[s], w[(s + d) % 5]);
            for x in 0..5u8 { *cnt.entry((pt(cls(p), xc(p) + x), pt(cls(q), xc(q) + x))).or_insert(0) += 1; }
        }}
        if cnt.len() != 400 || cnt.values().any(|&v| v != 1) { return Err(format!("(PO) d={}", d)); }
    }
    // (I): two different lines share at most one point of the thick row
    for a in 0..16 { for b in 0..16 { for t in 0..5 { for x in 0..5u8 {
        if a == b && t == 0 && x == 0 { continue; }
        let mut k = 0;
        for s in 0..5 { let q = walks[b][(s + t) % 5]; if walks[a][s] == pt(cls(q), xc(q) + x) { k += 1; } }
        if k > 1 { return Err("(I)".into()); }
    }}}}
    Ok(())
}

struct CompRes { ncand: usize, a: usize, full: u64, nodes: u64, found: Vec<[[([u8; 5], u8); 4]; 3]>, sols_a: Vec<Vec<usize>>, cands: Vec<Cand> }

// mode B: exact cover with block feasibility carried along (prunes partial covers that cannot be split into blocks)
fn complete_b(sw: &Blk, twists: &[u8; 3]) -> (usize, u64, u64, usize, Vec<[[u8; 5]; 16]>) {
    let mut cov = M::default();
    for j in 0..4 { for it in walk_items(&sw[j]) { assert!(!cov.get(it)); cov.set(it); } }
    let mut twmask = 0u8;
    for &c in twists { twmask |= 1 << c; }
    let cands = gen_cands(&cov, twmask);
    let mut map = vec![usize::MAX; 160];
    let mut k = 0;
    for i in 0..160 { if !cov.get(i) { map[i] = k; k += 1; } }
    let rows: Vec<Vec<usize>> = cands.iter().map(|c| c.it.iter().map(|&i| map[i]).collect()).collect();
    let mut tm = Vec::new();
    for cd in &cands {
        let mut a = [[0u32; 5]; 5];
        for c in 0..5u8 { for kk in 0..5u8 { let mut m = 0u32; for s in 0..5 { m |= 1 << pt(cls(cd.w[s]), xc(cd.w[s]) + c * s as u8 + kk); } a[c as usize][kk as usize] = m; } }
        tm.push(a);
    }
    let ctx = BCtx { tm, tw: cands.iter().map(|c| c.tw).collect(), twists: *twists };
    let mut dlx = Dlx::new(120, &rows);
    let mut found = Vec::new();
    let mut maxst = 0;
    let st0 = St { m: [0; 3], n: [0; 3], asg: [[(0, 0); 4]; 3] };
    dlx.search_b(vec![st0], &ctx, &mut found, &mut maxst);
    let mut rows16 = Vec::new();
    for st in &found {
        let mut w = [[0u8; 5]; 16];
        for j in 0..4 { w[j] = sw[j]; }
        for b in 0..3 { for j in 0..4 { let (ci, kk) = st.asg[b][j]; w[4 + 4 * b + j] = shift(&cands[ci as usize].w, kk); } }
        check_row(&w, twists).expect("mode B completion fails the definition check");
        rows16.push(w);
    }
    (cands.len(), dlx.nodes, found.len() as u64, maxst, rows16)
}

fn complete(sw: &Blk, twists: &[u8; 3]) -> CompRes {
    let mut cov = M::default();
    for j in 0..4 { for it in walk_items(&sw[j]) { assert!(!cov.get(it), "S block covers an item twice"); cov.set(it); } }
    assert_eq!(cov.count(), 40);
    let mut twmask = 0u8;
    for &c in twists { twmask |= 1 << c; }
    let cands = gen_cands(&cov, twmask);
    let mut map = vec![usize::MAX; 160];
    let mut k = 0;
    for i in 0..160 { if !cov.get(i) { map[i] = k; k += 1; } }
    let rows: Vec<Vec<usize>> = cands.iter().map(|c| c.it.iter().map(|&i| map[i]).collect()).collect();
    let mut dlx = Dlx::new(120, &rows);
    dlx.search();
    let mut full = 0;
    let mut found = Vec::new();
    for s in &dlx.sols {
        assert_eq!(s.len(), 12);
        full += stage_b(&cands, s, twists, &mut found);
    }
    for f in &found {
        let mut w = [[0u8; 5]; 16];
        for j in 0..4 { w[j] = sw[j]; }
        for b in 0..3 { for j in 0..4 { w[4 + 4 * b + j] = shift(&f[b][j].0, f[b][j].1); } }
        check_row(&w, twists).expect("completion fails the definition check");
    }
    CompRes { ncand: cands.len(), a: dlx.sols.len(), full, nodes: dlx.nodes, found, sols_a: dlx.sols.clone(), cands }
}

fn cmd_run(classes: &str, start: usize, end: usize, log: &str, transpose_too: bool, modeb: bool, step: usize, use_t: bool, bits: bool, cntmode: bool, zmode: bool, budget: u64) {
    let mut done = HashSet::new();
    if let Ok(f) = File::open(log) {
        for l in BufReader::new(f).lines() {
            let l = l.unwrap();
            let v: Vec<&str> = l.split_whitespace().collect();
            if v.len() > 2 && (v[0] == "C" || (v[0] == "ABORT" && budget != u64::MAX)) { done.insert(v[1].parse::<usize>().unwrap()); }
        }
    }
    let mut lf = OpenOptions::new().create(true).append(true).open(log).unwrap();
    let f = BufReader::new(File::open(classes).unwrap());
    for l in f.lines() {
        let l = l.unwrap();
        let v: Vec<&str> = l.split_whitespace().collect();
        let id: usize = v[0].parse().unwrap();
        if id < start || id >= end || (id - start) % step != 0 || done.contains(&id) { continue; }
        let g0 = parse_blk(&v[4..24]);
        let g = if use_t { transpose(&g0) } else { g0 };
        check_s31(&g).unwrap();
        let t0 = Instant::now();
        if zmode {
            let (nc, na, nodes, ab) = stage_a_compact(&g, &[0, 0, 0], budget);
            writeln!(lf, "C {} cand {} A {} nodes {} {} t {:.2}", id, nc, na, nodes, if ab { "ABORT" } else { "done" }, t0.elapsed().as_secs_f64()).unwrap();
            lf.flush().unwrap();
            continue;
        }
        if bits {
            let (nc, na, nodes, ab) = if cntmode { let r = stage_a_cnt(&g, &[0, 0, 0]); (r.0, r.1, r.2, false) } else { stage_a_bits_b(&g, &[0, 0, 0], budget) };
            if ab { writeln!(lf, "ABORT {} cand {} A {} nodes {} t {:.2}", id, nc, na, nodes, t0.elapsed().as_secs_f64()).unwrap(); lf.flush().unwrap(); continue; }
            writeln!(lf, "C {} cand {} A {} nodes {} t {:.2}", id, nc, na, nodes, t0.elapsed().as_secs_f64()).unwrap();
            lf.flush().unwrap();
            continue;
        }
        if modeb {
            let (nc, nodes, full, maxst, rows) = complete_b(&g, &[0, 0, 0]);
            writeln!(lf, "C {} cand {} full {} nodes {} maxstates {} t {:.2}", id, nc, full, nodes, maxst, t0.elapsed().as_secs_f64()).unwrap();
            for w in &rows { writeln!(lf, "SOL {} {:?}", id, w).unwrap(); }
            lf.flush().unwrap();
            continue;
        }
        let r = complete(&g, &[0, 0, 0]);
        let mut extra = String::new();
        if transpose_too {
            let r2 = complete(&transpose(&g), &[0, 0, 0]);
            extra = format!(" T cand {} A {} full {} nodes {}", r2.ncand, r2.a, r2.full, r2.nodes);
        }
        writeln!(lf, "C {} cand {} A {} full {} nodes {}{} t {:.2}", id, r.ncand, r.a, r.full, r.nodes, extra, t0.elapsed().as_secs_f64()).unwrap();
        lf.flush().unwrap();
        if r.full > 0 {
            for fnd in &r.found { writeln!(lf, "SOL {} {:?}", id, fnd).unwrap(); }
        }
    }
    writeln!(lf, "END {} {}", start, end).unwrap();
}

// ------------------------------------------------------------- controls (z-rows of code/order50: rows1_a1.txt and row2_a1_all.sol)
fn parse_el(s: &str) -> (u8, u8) {
    let mut it = s.split('.');
    let h: u8 = it.next().unwrap().parse().unwrap();
    let l: u8 = it.next().unwrap().parse().unwrap();
    (h, l)
}

// returns 16 walks (block b = columns 2b, 2b+1 and their z-images) and the twists of the 3 M blocks
fn zrow_walks(row1: &str, sol: &str, sign: i32) -> ([[u8; 5]; 16], [u8; 3], String) {
    let parts: Vec<&str> = row1.split('|').collect();
    let name = parts[0].trim().to_string();
    let cs: Vec<i32> = parts[1].split_whitespace().map(|x| x.parse().unwrap()).collect();
    let cells: Vec<&str> = parts[2].trim().split(';').collect();
    assert_eq!(cells.len(), 8);
    let mut el: Vec<Vec<(usize, u8, u8)>> = vec![vec![]; 8]; // per column: (row eps, h, lam)
    for (j, c) in cells.iter().enumerate() { for e in c.split_whitespace() { let (h, l) = parse_el(e); el[j].push((0, h, l)); } }
    let sv: Vec<&str> = sol.split_whitespace().collect();
    for e in &sv[2..] {
        let mut it = e.split(':');
        let j: usize = it.next().unwrap().parse().unwrap();
        let (h, l) = parse_el(it.next().unwrap());
        el[j].push((1, h, l));
    }
    let mut lw = [[255u8; 5]; 8];
    let mut zw = [[255u8; 5]; 8];
    for j in 0..8 {
        assert_eq!(el[j].len(), 5, "column {} has {} elements", j, el[j].len());
        for &(eps, h, l) in &el[j] {
            let v = h % 5;
            let e = h % 2;
            let s = ((5 - v) % 5) as usize;
            assert_eq!(lw[j][s], 255);
            lw[j][s] = pt(2 * eps as u8 + e, l);
            zw[j][s] = pt(2 * eps as u8 + (1 - e), l);
        }
    }
    let mut w = [[0u8; 5]; 16];
    for b in 0..4 {
        w[4 * b] = lw[2 * b];
        w[4 * b + 1] = zw[2 * b];
        w[4 * b + 2] = lw[2 * b + 1];
        w[4 * b + 3] = zw[2 * b + 1];
    }
    assert!(cs[0] == -1 && cs[1] == -1);
    let mut tw = [0u8; 3];
    for b in 1..4 { tw[b - 1] = (((sign * cs[2 * b]) % 5 + 5) % 5) as u8; }
    (w, tw, name)
}

fn cmd_ctrl(rows1: &str, sols: &str, nseed: usize, out: &str) {
    let r1: Vec<String> = BufReader::new(File::open(rows1).unwrap()).lines().map(|l| l.unwrap()).collect();
    let sl: Vec<String> = BufReader::new(File::open(sols).unwrap()).lines().map(|l| l.unwrap()).collect();
    let mut of = File::create(out).unwrap();
    let mut rows = Vec::new();
    let mut best_ok = 0;
    for sign in [1i32, -1] {
        let mut ok = 0;
        let mut rs = Vec::new();
        let mut errs: HashMap<String, usize> = HashMap::new();
        for s in &sl {
            let idx: usize = s.split_whitespace().nth(1).unwrap().parse().unwrap();
            let (w, tw, name) = zrow_walks(&r1[idx - 1], s, sign); // SOL numbers are 1-based line numbers
            match check_row(&w, &tw) {
                Ok(()) => { ok += 1; rs.push((w, tw, name, idx)); }
                Err(e) => { *errs.entry(e).or_insert(0) += 1; }
            }
        }
        writeln!(of, "twist sign {}: {} of {} z-rows pass (S)(M)(PO)(I); failures {:?}", sign, ok, sl.len(), errs).unwrap();
        println!("twist sign {}: {} of {} pass; failures {:?}", sign, ok, sl.len(), errs);
        if ok > best_ok { best_ok = ok; rows = rs; }
    }
    // pick seeds with different (type, twists, S block class) and run the completion
    let mut seen = HashSet::new();
    let mut nrun = 0;
    for (w, tw, name, idx) in &rows {
        let sb: Blk = [w[0], w[1], w[2], w[3]];
        let key = (name.clone(), *tw);
        if seen.contains(&key) { continue; }
        seen.insert(key);
        let t0 = Instant::now();
        let r = complete(&sb, tw);
        // is the known row among the completions?  compare the 12 M walks up to shift/rotation, per block
        let mut known: Vec<Vec<[u8; 5]>> = (0..3).map(|b| { let mut v: Vec<[u8; 5]> = (0..4).map(|j| rot_canon(&w[4 + 4 * b + j])).collect(); v.sort(); v }).collect();
        known.sort();
        let mut hit = 0;
        for f in &r.found {
            let mut got: Vec<Vec<[u8; 5]>> = (0..3).map(|b| { let mut v: Vec<[u8; 5]> = (0..4).map(|j| rot_canon(&f[b][j].0)).collect(); v.sort(); v }).collect();
            got.sort();
            if got == known { hit += 1; }
        }
        let ta = t0.elapsed().as_secs_f64();
        let t1 = Instant::now();
        let (_, nb, fb, maxst, rowsb) = complete_b(&sb, tw);
        let mut hitb = 0;
        for f in &rowsb {
            let mut got: Vec<Vec<[u8; 5]>> = (0..3).map(|b| { let mut v: Vec<[u8; 5]> = (0..4).map(|j| rot_canon(&f[4 + 4 * b + j])).collect(); v.sort(); v }).collect();
            got.sort();
            if got == known { hitb += 1; }
        }
        let line = format!("seed row1#{} {} twists {:?}: cand {} stageA {} full {} nodes {} known-row-found {} t {:.1}s | mode B: full {} nodes {} maxstates {} known-row-found {} t {:.1}s",
            idx, name, tw, r.ncand, r.a, r.full, r.nodes, hit, ta, fb, nb, maxst, hitb, t1.elapsed().as_secs_f64());
        println!("{}", line);
        writeln!(of, "{}", line).unwrap();
        of.flush().unwrap();
        nrun += 1;
        if nrun >= nseed { break; }
    }
}

// mass check: for every class, the number of distinct gauge-satisfying normal forms N(hD) (h over the 1920 transforms);
// their sum must be the number of blocks generated by d00 (1,291,128), which checks that the enumeration missed nothing.
fn cmd_mass(classes: &str) {
    let perms = perms4();
    let mut total = 0u64;
    let mut stab_hist: HashMap<usize, usize> = HashMap::new();
    for l in BufReader::new(File::open(classes).unwrap()).lines() {
        let l = l.unwrap();
        let v: Vec<&str> = l.split_whitespace().collect();
        let g = parse_blk(&v[4..24]);
        let mut set = HashSet::new();
        let mut nvalid = 0;
        for kv in 1..5usize { for t in 0..5usize { for pi in &perms { for ku in 1..5u8 {
            let mut hh = [[0u8; 5]; 4];
            for jj in 0..4 {
                let ni = pi[cls(g[jj][t]) as usize] as usize;
                for s in 0..5 { let q = g[jj][(kv * s + t) % 5]; hh[ni][s] = pt(pi[cls(q) as usize], (ku * xc(q)) % 5); }
            }
            if hh[0][0] != hh[0][1] { continue; }
            nvalid += 1;
            set.insert(normalize(&hh));
        }}}}
        assert_eq!(nvalid, 384);
        total += set.len() as u64;
        *stab_hist.entry(384 / set.len()).or_insert(0) += 1;
    }
    let mut h: Vec<_> = stab_hist.into_iter().collect();
    h.sort();
    println!("sum of gauge orbit sizes {}  (|stabiliser| histogram {:?})", total, h);
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a[1].as_str() {
        "d00" => cmd_d00(&a[2]),
        // run CLASSES START END LOG FLAGS STEP   FLAGS: A (stage A + B), AT (also transpose), B (mode B), BT (mode B on the transpose)
        "run" => cmd_run(&a[2], a[3].parse().unwrap(), a[4].parse().unwrap(), &a[5], a[6] == "AT", a[6].starts_with('B'), a[7].parse().unwrap(), a[6] == "BT" || a[6] == "XT" || a[6] == "YT" || a[6] == "ZT", a[6].starts_with('X') || a[6].starts_with('Y'), a[6].starts_with('Y'), a[6].starts_with('Z'), if a.len() > 8 { a[8].parse().unwrap() } else { u64::MAX }),
        "ctrl" => cmd_ctrl(&a[2], &a[3], a[4].parse().unwrap(), &a[5]),
        "mass" => cmd_mass(&a[2]),
        _ => panic!("unknown command"),
    }
}
