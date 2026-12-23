// indep50: 位数 20 の平面の模型 HQ(H = Z5 x Z10 など)の独立な再計算。
// 元のコードは読んでいない。分割: 列の組(ブロック = 4 セル: 行1・行2 × 列 (b,1),(b,2))を
// 列の平行移動を除いて全列挙し、差の 3 種(行1 内・行2 内・行1→行2)の 120 ビットの
// exact cover として 4 ブロックを半分照合で組む。行 3 は exact cover(交差 + (ii))の深さ優先。
use std::collections::HashMap;
use std::fs;
use std::io::{BufWriter, Write};
use std::time::Instant;

struct Cfg {
    ng: usize,
    n: usize,
    mul: Vec<Vec<usize>>,
    inv: Vec<usize>,
    w: Vec<usize>,
    z: Vec<usize>,
    wp: Vec<Vec<usize>>,
    w3: Vec<Vec<usize>>,
    auts: Vec<Vec<usize>>,
}

fn parse_cfg(path: &str) -> Cfg {
    let s = fs::read_to_string(path).expect("cfg");
    let t: Vec<&str> = s.split_whitespace().collect();
    let mut p = 0;
    let mut ng = 0;
    let mut n = 0;
    let mut mul = vec![];
    let mut w = vec![];
    let mut z = vec![];
    let mut wp = vec![];
    let mut w3 = vec![];
    let mut auts: Vec<Vec<usize>> = vec![];
    let rd = |p: &mut usize| -> usize {
        let v = t[*p].parse::<usize>().unwrap();
        *p += 1;
        v
    };
    while p < t.len() {
        let k = t[p];
        p += 1;
        match k {
            "order" => ng = rd(&mut p),
            "n" => n = rd(&mut p),
            "table" => {
                for _ in 0..ng {
                    let mut r = vec![];
                    for _ in 0..ng {
                        r.push(rd(&mut p));
                    }
                    mul.push(r);
                }
            }
            "W" | "Z" | "Wp" | "W3" => {
                let c = rd(&mut p);
                let v: Vec<usize> = (0..c).map(|_| rd(&mut p)).collect();
                match k {
                    "W" => w = v,
                    "Z" => z = v,
                    "Wp" => wp.push(v),
                    _ => w3.push(v),
                }
            }
            "blocks" | "w3count" | "auts" => {
                rd(&mut p);
            }
            "aut" => {
                let v: Vec<usize> = (0..ng).map(|_| rd(&mut p)).collect();
                auts.push(v);
            }
            "end" => break,
            _ => panic!("bad token {}", k),
        }
    }
    assert!(ng <= 64);
    for x in 0..ng {
        assert_eq!(mul[0][x], x, "identity must be 0");
    }
    let mut inv = vec![0; ng];
    for a in 0..ng {
        for b in 0..ng {
            if mul[a][b] == 0 {
                inv[a] = b;
            }
        }
    }
    for a in 0..ng {
        for b in 0..ng {
            assert_eq!(mul[a][b], mul[b][a], "H must be abelian");
        }
    }
    // 自己同型であることを確かめる
    for a in &auts {
        for x in 0..ng {
            for y in 0..ng {
                assert_eq!(a[mul[x][y]], mul[a[x]][a[y]], "aut is not a homomorphism");
            }
        }
        let mut sv = a.clone();
        sv.sort();
        assert!(sv.iter().enumerate().all(|(i, &v)| i == v), "aut not bijective");
    }
    Cfg { ng, n, mul, inv, w, z, wp, w3, auts }
}

impl Cfg {
    #[inline]
    fn dif(&self, a: usize, b: usize) -> usize {
        self.mul[self.inv[a]][b]
    }
    fn tr(&self, m: u64, t: usize) -> u64 {
        let mut r = 0u64;
        let mut x = m;
        while x != 0 {
            let i = x.trailing_zeros() as usize;
            x &= x - 1;
            r |= 1u64 << self.mul[t][i];
        }
        r
    }
    fn cosets(&self, sub: &[usize]) -> (Vec<usize>, usize) {
        let mut c = vec![usize::MAX; self.ng];
        let mut k = 0;
        for x in 0..self.ng {
            if c[x] == usize::MAX {
                for &s in sub {
                    c[self.mul[x][s]] = k;
                }
                k += 1;
            }
        }
        (c, k)
    }
    fn mask(v: &[usize]) -> u64 {
        v.iter().fold(0u64, |m, &x| m | (1u64 << x))
    }
}

fn bits(m: u64) -> Vec<usize> {
    let mut v = vec![];
    let mut x = m;
    while x != 0 {
        v.push(x.trailing_zeros() as usize);
        x &= x - 1;
    }
    v
}

#[derive(Clone, Copy)]
struct Block {
    a: u64, // D_(1,(b,1))
    b: u64, // D_(1,(b,2))
    c: u64, // D_(2,(b,1))
    e: u64, // D_(2,(b,2))
    key: u128,
}

#[inline]
fn enc(x: u64, y: u64) -> u128 {
    ((x as u128) << 64) | (y as u128)
}

struct BlockEnum<'a> {
    g: &'a Cfg,
    cosw: Vec<Vec<usize>>,
    kw: usize,
    wpc: Vec<usize>,
    wpsub: Vec<usize>,
    di: Vec<i32>,
    m: usize,
    out: Vec<Block>,
    sa: Vec<usize>,
    sc: Vec<usize>,
    sb: Vec<usize>,
    se: Vec<usize>,
    d1: u64,
    d2: u64,
    dx: u64,
    nodes: u64,
    col1_count: u64,
}

impl<'a> BlockEnum<'a> {
    fn new(g: &'a Cfg, wpsub: &[usize]) -> Self {
        let (wc, kw) = g.cosets(&g.w);
        let mut cosw = vec![vec![]; kw];
        for x in 0..g.ng {
            cosw[wc[x]].push(x);
        }
        let (wpc, _) = g.cosets(wpsub);
        let wm = Cfg::mask(&g.w);
        let mut di = vec![-1i32; g.ng];
        let mut m = 0;
        for x in 0..g.ng {
            if wm >> x & 1 == 0 {
                di[x] = m as i32;
                m += 1;
            }
        }
        BlockEnum {
            g,
            cosw,
            kw,
            wpc,
            wpsub: wpsub.to_vec(),
            di,
            m,
            out: vec![],
            sa: vec![],
            sc: vec![],
            sb: vec![],
            se: vec![],
            d1: 0,
            d2: 0,
            dx: 0,
            nodes: 0,
            col1_count: 0,
        }
    }
    fn self_add(&self, cell: &[usize], x: usize, dm: u64) -> Option<u64> {
        let mut d = dm;
        for &y in cell {
            let g1 = self.g.dif(y, x);
            let g2 = self.g.dif(x, y);
            if g1 == g2 || self.di[g1] < 0 || self.di[g2] < 0 {
                return None;
            }
            if d >> g1 & 1 == 1 || d >> g2 & 1 == 1 {
                return None;
            }
            d |= (1u64 << g1) | (1u64 << g2);
        }
        Some(d)
    }
    fn cross_add(&self, ones: &[usize], twos: &[usize], dm: u64) -> Option<u64> {
        let mut d = dm;
        for &a in ones {
            for &c in twos {
                let g = self.g.dif(a, c);
                if self.di[g] < 0 || d >> g & 1 == 1 {
                    return None;
                }
                d |= 1u64 << g;
            }
        }
        Some(d)
    }
    fn col1(&mut self, k: usize, wa: u64, wcm: u64) {
        self.nodes += 1;
        if k == self.kw {
            let ma = Cfg::mask(&self.sa);
            let mc = Cfg::mask(&self.sc);
            let cur = enc(ma, mc);
            for &x in self.sa.iter().chain(self.sc.iter()) {
                if x == 0 {
                    continue;
                }
                let t = self.g.inv[x];
                if enc(self.g.tr(ma, t), self.g.tr(mc, t)) < cur {
                    return;
                }
            }
            self.col1_count += 1;
            let kwp = self.g.ng / self.wpsub.len();
            let full = (1u64 << kwp) - 1;
            self.col2(0, full & !wa, full & !wcm);
            return;
        }
        let elems: Vec<usize> = if k == 0 { vec![0] } else { self.cosw[k].clone() };
        for x in elems {
            let cw = self.wpc[x];
            if wa >> cw & 1 == 0 {
                if let Some(d1) = self.self_add(&self.sa, x, self.d1) {
                    if let Some(dx) = self.cross_add(&[x], &self.sc, self.dx) {
                        let (o1, ox) = (self.d1, self.dx);
                        self.d1 = d1;
                        self.dx = dx;
                        self.sa.push(x);
                        self.col1(k + 1, wa | 1 << cw, wcm);
                        self.sa.pop();
                        self.d1 = o1;
                        self.dx = ox;
                    }
                }
            }
            if wcm >> cw & 1 == 0 {
                if let Some(d2) = self.self_add(&self.sc, x, self.d2) {
                    if let Some(dx) = self.cross_add(&self.sa, &[x], self.dx) {
                        let (o2, ox) = (self.d2, self.dx);
                        self.d2 = d2;
                        self.dx = dx;
                        self.sc.push(x);
                        self.col1(k + 1, wa, wcm | 1 << cw);
                        self.sc.pop();
                        self.d2 = o2;
                        self.dx = ox;
                    }
                }
            }
        }
    }
    fn col2(&mut self, k: usize, rb: u64, re: u64) {
        self.nodes += 1;
        if k == self.kw {
            if rb != 0 || re != 0 {
                return;
            }
            let mb = Cfg::mask(&self.sb);
            let me = Cfg::mask(&self.se);
            let cur = enc(mb, me);
            for &w in &self.wpsub {
                if w == 0 {
                    continue;
                }
                if enc(self.g.tr(mb, w), self.g.tr(me, w)) < cur {
                    return;
                }
            }
            let key = self.keyof(self.d1, self.d2, self.dx);
            self.out.push(Block { a: Cfg::mask(&self.sa), b: mb, c: Cfg::mask(&self.sc), e: me, key });
            return;
        }
        for i in 0..self.cosw[k].len() {
            let y = self.cosw[k][i];
            let cw = self.wpc[y];
            if rb >> cw & 1 == 1 {
                if let Some(d1) = self.self_add(&self.sb, y, self.d1) {
                    if let Some(dx) = self.cross_add(&[y], &self.se, self.dx) {
                        let (o1, ox) = (self.d1, self.dx);
                        self.d1 = d1;
                        self.dx = dx;
                        self.sb.push(y);
                        self.col2(k + 1, rb & !(1 << cw), re);
                        self.sb.pop();
                        self.d1 = o1;
                        self.dx = ox;
                    }
                }
            }
            if re >> cw & 1 == 1 {
                if let Some(d2) = self.self_add(&self.se, y, self.d2) {
                    if let Some(dx) = self.cross_add(&self.sb, &[y], self.dx) {
                        let (o2, ox) = (self.d2, self.dx);
                        self.d2 = d2;
                        self.dx = dx;
                        self.se.push(y);
                        self.col2(k + 1, rb, re & !(1 << cw));
                        self.se.pop();
                        self.d2 = o2;
                        self.dx = ox;
                    }
                }
            }
        }
    }
    fn keyof(&self, d1: u64, d2: u64, dx: u64) -> u128 {
        let mut key = 0u128;
        for (s, d) in [d1, d2, dx].iter().enumerate() {
            for x in bits(*d) {
                key |= 1u128 << (s * self.m + self.di[x] as usize);
            }
        }
        key
    }
}

// 実在の配列のブロックに同じ正規形をかけ、列 (b,1),(b,2) の平行移動を返す
fn canon_block(g: &Cfg, wpsub: &[usize], a: u64, b: u64, c: u64, e: u64) -> (usize, usize) {
    let mut best = (u128::MAX, 0usize);
    for x in bits(a | c) {
        let t = g.inv[x];
        let v = enc(g.tr(a, t), g.tr(c, t));
        if v < best.0 {
            best = (v, t);
        }
    }
    let t1 = best.1;
    let (b1, e1) = (g.tr(b, t1), g.tr(e, t1));
    let mut bw = (u128::MAX, 0usize);
    for &w in wpsub {
        let v = enc(g.tr(b1, w), g.tr(e1, w));
        if v < bw.0 {
            bw = (v, w);
        }
    }
    (t1, g.mul[t1][bw.1])
}

fn enum_all_blocks(g: &Cfg) -> Vec<Vec<Block>> {
    let mut cache: Vec<(Vec<usize>, Vec<Block>)> = vec![];
    let mut res = vec![];
    for (bi, wp) in g.wp.iter().enumerate() {
        let mut s = wp.clone();
        s.sort();
        if let Some((_, v)) = cache.iter().find(|(k, _)| *k == s) {
            res.push(v.clone());
            eprintln!("block {}: (same subgroup) {} blocks", bi, v.len());
            continue;
        }
        let t0 = Instant::now();
        let mut be = BlockEnum::new(g, wp);
        be.col1(0, 0, 0);
        let mut hist: HashMap<(u32, u32), u64> = HashMap::new();
        for bl in &be.out {
            *hist.entry((bl.a.count_ones(), bl.b.count_ones())).or_insert(0) += 1;
        }
        let mut hv: Vec<_> = hist.into_iter().collect();
        hv.sort();
        eprintln!(
            "block {}: col1 {} , blocks {} , nodes {} , {:.1}s , sizes(|A|,|B|) {:?}",
            bi,
            be.col1_count,
            be.out.len(),
            be.nodes,
            t0.elapsed().as_secs_f64(),
            hv
        );
        cache.push((s, be.out.clone()));
        res.push(be.out);
    }
    res
}

fn side(lists: &[Vec<Block>], pos: usize, end: usize, key: u128, cur: &mut Vec<u32>, out: &mut Vec<(u128, Vec<u32>)>) {
    if pos == end {
        out.push((key, cur.clone()));
        return;
    }
    for (i, bl) in lists[pos].iter().enumerate() {
        if bl.key & key == 0 {
            cur.push(i as u32);
            side(lists, pos + 1, end, key | bl.key, cur, out);
            cur.pop();
        }
    }
}

// 半分照合で nb ブロックの exact cover
fn combine(lists: &[Vec<Block>], full: u128) -> Vec<Vec<u32>> {
    combine_q(lists, full, true)
}

fn combine_q(lists: &[Vec<Block>], full: u128, verbose: bool) -> Vec<Vec<u32>> {
    let nb = lists.len();
    let h = nb / 2;
    let t0 = Instant::now();
    let mut right = vec![];
    side(lists, h, nb, 0, &mut vec![], &mut right);
    if verbose {
        eprintln!("right half: {} combos ({:.1}s)", right.len(), t0.elapsed().as_secs_f64());
    }
    let mut map: HashMap<u128, Vec<usize>> = HashMap::new();
    for (i, (k, _)) in right.iter().enumerate() {
        map.entry(*k).or_default().push(i);
    }
    let mut left = vec![];
    side(lists, 0, h, 0, &mut vec![], &mut left);
    if verbose {
        eprintln!("left half: {} combos ({:.1}s)", left.len(), t0.elapsed().as_secs_f64());
    }
    let mut sols = vec![];
    for (k, v) in &left {
        if let Some(rs) = map.get(&(full ^ k)) {
            for &r in rs {
                let mut s = v.clone();
                s.extend_from_slice(&right[r].1);
                sols.push(s);
            }
        }
    }
    sols
}

fn cells_of(lists: &[Vec<Block>], s: &[u32]) -> (Vec<u64>, Vec<u64>) {
    let mut r1 = vec![];
    let mut r2 = vec![];
    for (b, &i) in s.iter().enumerate() {
        let bl = &lists[b][i as usize];
        r1.push(bl.a);
        r1.push(bl.b);
        r2.push(bl.c);
        r2.push(bl.e);
    }
    (r1, r2)
}

fn corr(g: &Cfg, x: &[u64], y: &[u64]) -> Vec<i64> {
    let mut v = vec![0i64; g.ng];
    for j in 0..x.len() {
        for a in bits(x[j]) {
            for b in bits(y[j]) {
                v[g.dif(a, b)] += 1;
            }
        }
    }
    v
}

// 式 (i)(ii)(iii) を定義どおりに確かめる(探索とは別の書き方)
fn verify_pair(g: &Cfg, r1: &[u64], r2: &[u64]) -> bool {
    let wm = Cfg::mask(&g.w);
    let (wc, kw) = g.cosets(&g.w);
    let nb = g.wp.len();
    for j in 0..2 * nb {
        if r1[j] & r2[j] != 0 {
            return false;
        }
        let mut seen = vec![0; kw];
        for x in bits(r1[j] | r2[j]) {
            seen[wc[x]] += 1;
        }
        if seen.iter().any(|&c| c != 1) {
            return false;
        }
    }
    for b in 0..nb {
        let (pc, kp) = g.cosets(&g.wp[b]);
        for r in [r1, r2] {
            if r[2 * b] & r[2 * b + 1] != 0 {
                return false;
            }
            let mut seen = vec![0; kp];
            for x in bits(r[2 * b] | r[2 * b + 1]) {
                seen[pc[x]] += 1;
            }
            if seen.iter().any(|&c| c != 1) {
                return false;
            }
        }
    }
    for (x, y, d) in [(r1, r1, 1), (r2, r2, 1), (r1, r2, 0)] {
        let v = corr(g, x, y);
        for h in 0..g.ng {
            let want = if wm >> h & 1 == 1 { 0 } else { 1 } + if h == 0 && d == 1 { g.n as i64 } else { 0 };
            if v[h] != want {
                return false;
            }
        }
    }
    true
}

// 行 3 の式を定義どおりに確かめる
fn verify_row3(g: &Cfg, r1: &[u64], r2: &[u64], r3: &[u64], w3: Option<&[usize]>) -> bool {
    for r in [r1, r2] {
        let v = corr(g, r, r3);
        if v.iter().any(|&c| c != 1) {
            return false;
        }
    }
    let nb = g.wp.len();
    for b in 0..nb {
        let (pc, kp) = g.cosets(&g.wp[b]);
        if r3[2 * b] & r3[2 * b + 1] != 0 {
            return false;
        }
        let mut seen = vec![0; kp];
        for x in bits(r3[2 * b] | r3[2 * b + 1]) {
            seen[pc[x]] += 1;
        }
        if seen.iter().any(|&c| c != 1) {
            return false;
        }
    }
    let v = corr(g, r3, r3);
    let zm = Cfg::mask(&g.z);
    match w3 {
        None => {
            for h in 1..g.ng {
                if v[h] > 1 || (zm >> h & 1 == 1 && v[h] != 0) {
                    return false;
                }
            }
        }
        Some(w) => {
            let m = Cfg::mask(w);
            for h in 0..g.ng {
                let want = if m >> h & 1 == 1 { 0 } else { 1 } + if h == 0 { g.n as i64 } else { 0 };
                if v[h] != want {
                    return false;
                }
            }
        }
    }
    true
}

struct Row3<'a> {
    g: &'a Cfg,
    opts: Vec<(usize, usize, u128)>,
    item_opts: Vec<Vec<usize>>,
    full: u128,
    forb: u64,
    strong_target: Option<u32>,
    cells: Vec<u64>,
    used: u64,
    sols: Vec<Vec<u64>>,
    nsol: u64,
    nodes: u64,
    store_limit: usize,
}

impl<'a> Row3<'a> {
    fn new(g: &'a Cfg, r1: &[u64], r2: &[u64], forb: u64, strong: bool) -> Self {
        let nb = g.wp.len();
        let mut base = 2 * g.ng;
        let mut wpcs = vec![];
        for b in 0..nb {
            let (pc, kp) = g.cosets(&g.wp[b]);
            wpcs.push((pc, base));
            base += kp;
        }
        let nitems = base;
        assert!(nitems <= 128);
        let mut opts = vec![];
        for j in 0..2 * nb {
            let b = j / 2;
            for h in 0..g.ng {
                let mut m = 0u128;
                for d in bits(r1[j]) {
                    m |= 1u128 << g.dif(d, h);
                }
                for d in bits(r2[j]) {
                    m |= 1u128 << (g.ng + g.dif(d, h));
                }
                m |= 1u128 << (wpcs[b].1 + wpcs[b].0[h]);
                opts.push((j, h, m));
            }
        }
        let mut item_opts = vec![vec![]; nitems];
        for (i, o) in opts.iter().enumerate() {
            for it in 0..nitems {
                if o.2 >> it & 1 == 1 {
                    item_opts[it].push(i);
                }
            }
        }
        let full = if nitems == 128 { u128::MAX } else { (1u128 << nitems) - 1 };
        let strong_target = if strong { Some((g.ng - forb.count_ones() as usize) as u32) } else { None };
        Row3 { g, opts, item_opts, full, forb, strong_target, cells: vec![0; 2 * nb], used: 0, sols: vec![], nsol: 0, nodes: 0, store_limit: 100000 }
    }
    fn ok(&self, oi: usize, cov: u128) -> Option<u64> {
        let (j, h, m) = self.opts[oi];
        if m & cov != 0 {
            return None;
        }
        let mut u = self.used;
        for y in bits(self.cells[j]) {
            let g1 = self.g.dif(y, h);
            let g2 = self.g.dif(h, y);
            if g1 == g2 || self.forb >> g1 & 1 == 1 || self.forb >> g2 & 1 == 1 {
                return None;
            }
            if u >> g1 & 1 == 1 || u >> g2 & 1 == 1 {
                return None;
            }
            u |= (1u64 << g1) | (1u64 << g2);
        }
        Some(u)
    }
    fn dfs(&mut self, cov: u128) {
        self.nodes += 1;
        if cov == self.full {
            if let Some(t) = self.strong_target {
                if self.used.count_ones() != t {
                    return;
                }
            }
            self.nsol += 1;
            if self.sols.len() < self.store_limit {
                self.sols.push(self.cells.clone());
            }
            return;
        }
        let mut best_it = usize::MAX;
        let mut best_c = usize::MAX;
        let mut rest = self.full & !cov;
        while rest != 0 {
            let it = rest.trailing_zeros() as usize;
            rest &= rest - 1;
            let mut c = 0;
            for &oi in &self.item_opts[it] {
                if self.ok(oi, cov).is_some() {
                    c += 1;
                    if c >= best_c {
                        break;
                    }
                }
            }
            if c < best_c {
                best_c = c;
                best_it = it;
                if c == 0 {
                    return;
                }
            }
        }
        let list = self.item_opts[best_it].clone();
        for oi in list {
            if let Some(u) = self.ok(oi, cov) {
                let (j, h, m) = self.opts[oi];
                let ou = self.used;
                self.used = u;
                self.cells[j] |= 1u64 << h;
                self.dfs(cov | m);
                self.cells[j] &= !(1u64 << h);
                self.used = ou;
            }
        }
    }
}

fn hexs(v: &[u64]) -> String {
    v.iter().map(|x| format!("{:x}", x)).collect::<Vec<_>>().join(" ")
}

fn parse_hex_line(s: &str) -> Vec<u64> {
    s.split_whitespace().map(|x| u64::from_str_radix(x, 16).unwrap()).collect()
}

fn full_key(g: &Cfg) -> u128 {
    let m = g.ng - g.w.len();
    let nbits = 3 * m;
    if nbits == 128 { u128::MAX } else { (1u128 << nbits) - 1 }
}

fn row1_rec(g: &Cfg, k: usize, kp: usize, cos: &Vec<Vec<usize>>, choice: &mut Vec<(usize, usize)>, wp: &[usize], di: &[i32], out: &mut Vec<Block>) {
    if k == kp {
        let mut a = 0u64;
        let mut b = 0u64;
        for &(x, s) in choice.iter() {
            if s == 0 {
                a |= 1 << x
            } else {
                b |= 1 << x
            }
        }
        // 差(先に確かめて軽くする)
        let mut d = 0u64;
        for cell in [a, b] {
            let v = bits(cell);
            for &x in &v {
                for &y in &v {
                    if x == y {
                        continue;
                    }
                    let q = g.dif(x, y);
                    if di[q] < 0 || d >> q & 1 == 1 {
                        return;
                    }
                    d |= 1 << q;
                }
            }
        }
        // 正規形: 像のうち単位元を A∪B に含むものの中で最小(単位元は 0 番)
        let cur = enc(a, b);
        for t in 0..g.ng {
            for &w in wp {
                let (ta, tb) = (g.tr(a, t), g.tr(b, g.mul[t][w]));
                if (ta | tb) & 1 == 1 && enc(ta, tb) < cur {
                    return;
                }
            }
        }
        let mut key = 0u128;
        for x in bits(d) {
            key |= 1u128 << di[x];
        }
        out.push(Block { a, b, c: 0, e: 0, key });
        return;
    }
    let el: Vec<usize> = if k == 0 { vec![0] } else { cos[k].clone() };
    for x in el {
        for s in 0..2 {
            choice[k] = (x, s);
            row1_rec(g, k + 1, kp, cos, choice, wp, di, out);
        }
    }
}

// 行 1 だけ: 半ブロック (A,B) を (t, t·w) の平行移動の像の最小で正規化
fn row1_only(g: &Cfg) -> Vec<Vec<u64>> {
    let wm = Cfg::mask(&g.w);
    let mut di = vec![-1i32; g.ng];
    let mut m = 0;
    for x in 0..g.ng {
        if wm >> x & 1 == 0 {
            di[x] = m as i32;
            m += 1;
        }
    }
    let mut lists: Vec<Vec<Block>> = vec![];
    for wp in &g.wp {
        let (pc, kp) = g.cosets(wp);
        let mut cos = vec![vec![]; kp];
        for x in 0..g.ng {
            cos[pc[x]].push(x);
        }
        let mut out = vec![];
        let mut choice = vec![(0usize, 0usize); kp];
        row1_rec(g, 0, kp, &cos, &mut choice, wp, &di, &mut out);
        eprintln!("row1 half-blocks: {}", out.len());
        lists.push(out);
    }
    let full = (1u128 << m) - 1;
    let sols = combine(&lists, full);
    let mut rows = vec![];
    for s in &sols {
        let mut r = vec![];
        for (b, &i) in s.iter().enumerate() {
            r.push(lists[b][i as usize].a);
            r.push(lists[b][i as usize].b);
        }
        let v = corr(g, &r, &r);
        for h in 0..g.ng {
            let want = if wm >> h & 1 == 1 { 0 } else { 1 } + if h == 0 { g.n as i64 } else { 0 };
            assert_eq!(v[h], want);
        }
        rows.push(r);
    }
    rows
}

// ---- 行 1 → 行 2(ブロックごとの補完を列挙して半分照合) ----
struct CompEnum<'a> {
    g: &'a Cfg,
    pc: Vec<usize>,
    di: Vec<i32>,
    m: usize,
    slots: Vec<(usize, usize)>,
    cosw: Vec<Vec<usize>>,
    av: Vec<usize>,
    bv: Vec<usize>,
    sc: Vec<usize>,
    se: Vec<usize>,
    out: Vec<Block>,
    fix0: bool, // 行 2 の W-平行移動の正規化: 枠 0 の元を類の最小元に
}

impl<'a> CompEnum<'a> {
    fn rec(&mut self, k: usize, usedp: u64, d2: u64, dx: u64) {
        if k == self.slots.len() {
            let mut key = 0u128;
            for x in bits(d2) {
                key |= 1u128 << self.di[x];
            }
            for x in bits(dx) {
                key |= 1u128 << (self.m + self.di[x] as usize);
            }
            self.out.push(Block { a: Cfg::mask(&self.sc), b: Cfg::mask(&self.se), c: 0, e: 0, key });
            return;
        }
        let (side, cw) = self.slots[k];
        let lim = if self.fix0 && k == 0 { 1 } else { self.cosw[cw].len() };
        for i in 0..lim {
            let x = self.cosw[cw][i];
            let p = self.pc[x];
            if usedp >> p & 1 == 1 {
                continue;
            }
            // 行 2 の中の差
            let cell = if side == 0 { &self.sc } else { &self.se };
            let mut nd = d2;
            let mut ok = true;
            for &y in cell {
                let g1 = self.g.dif(y, x);
                let g2 = self.g.dif(x, y);
                if g1 == g2 || self.di[g1] < 0 || self.di[g2] < 0 || nd >> g1 & 1 == 1 || nd >> g2 & 1 == 1 {
                    ok = false;
                    break;
                }
                nd |= (1u64 << g1) | (1u64 << g2);
            }
            if !ok {
                continue;
            }
            // 行 1 → 行 2 の差
            let ones = if side == 0 { &self.av } else { &self.bv };
            let mut nx = dx;
            for &a in ones {
                let q = self.g.dif(a, x);
                if self.di[q] < 0 || nx >> q & 1 == 1 {
                    ok = false;
                    break;
                }
                nx |= 1u64 << q;
            }
            if !ok {
                continue;
            }
            if side == 0 { self.sc.push(x) } else { self.se.push(x) }
            self.rec(k + 1, usedp | 1 << p, nd, nx);
            if side == 0 { self.sc.pop(); } else { self.se.pop(); }
        }
    }
}

fn row2_for(g: &Cfg, r1: &[u64], norm: bool) -> (Vec<Vec<u64>>, Vec<usize>) {
    let (wc, kw) = g.cosets(&g.w);
    let mut cosw = vec![vec![]; kw];
    for x in 0..g.ng {
        cosw[wc[x]].push(x);
    }
    let wm = Cfg::mask(&g.w);
    let mut di = vec![-1i32; g.ng];
    let mut m = 0;
    for x in 0..g.ng {
        if wm >> x & 1 == 0 {
            di[x] = m as i32;
            m += 1;
        }
    }
    let nb = g.wp.len();
    let mut lists = vec![];
    let mut sizes = vec![];
    for b in 0..nb {
        let (a, bb) = (r1[2 * b], r1[2 * b + 1]);
        let ca = bits(a).iter().fold(0u64, |s, &x| s | 1 << wc[x]);
        let cb = bits(bb).iter().fold(0u64, |s, &x| s | 1 << wc[x]);
        let mut slots = vec![];
        for k in 0..kw {
            if ca >> k & 1 == 0 {
                slots.push((0, k));
            }
        }
        for k in 0..kw {
            if cb >> k & 1 == 0 {
                slots.push((1, k));
            }
        }
        let (pc, _) = g.cosets(&g.wp[b]);
        let mut ce = CompEnum { g, pc, di: di.clone(), m, slots, cosw: cosw.clone(), av: bits(a), bv: bits(bb), sc: vec![], se: vec![], out: vec![], fix0: norm && b == 0 };
        ce.rec(0, 0, 0, 0);
        sizes.push(ce.out.len());
        lists.push(ce.out);
    }
    let full = if 2 * m == 128 { u128::MAX } else { (1u128 << (2 * m)) - 1 };
    let sols = combine_q(&lists, full, false);
    let mut res = vec![];
    for s in &sols {
        let mut r2 = vec![];
        for (b, &i) in s.iter().enumerate() {
            r2.push(lists[b][i as usize].a);
            r2.push(lists[b][i as usize].b);
        }
        res.push(r2);
    }
    (res, sizes)
}

// 行 1 の正規形(半ブロックごと、(t, t·w) の像で単位元を含むものの最小)に合わせる平行移動
fn canon_half(g: &Cfg, wp: &[usize], a: u64, b: u64) -> (usize, usize) {
    let mut best = (u128::MAX, 0, 0);
    for t in 0..g.ng {
        for &w in wp {
            let tw = g.mul[t][w];
            let (ta, tb) = (g.tr(a, t), g.tr(b, tw));
            if (ta | tb) & 1 == 1 && enc(ta, tb) < best.0 {
                best = (enc(ta, tb), t, tw);
            }
        }
    }
    (best.1, best.2)
}

fn strip_idx(l: &str) -> &str {
    match l.find(';') {
        Some(p) => &l[p + 1..],
        None => l,
    }
}


// ---- 行 1 の対称性: (φ ∈ Aut H で W を保つ, ブロックの並べ替え π, ブロックごとの β の入れ替え) ----
#[derive(Clone)]
struct Sym {
    phi: Vec<usize>,
    perm: Vec<usize>,
    swap: u32,
}

fn sym_group(g: &Cfg) -> Vec<Sym> {
    let nb = g.wp.len();
    let mut ph: Vec<Vec<usize>> = vec![(0..g.ng).collect()];
    for a in &g.auts {
        if !ph.contains(a) {
            ph.push(a.clone());
        }
    }
    let sorted = |v: &Vec<usize>| {
        let mut x = v.clone();
        x.sort();
        x
    };
    let wsort = sorted(&g.w);
    let wps: Vec<Vec<usize>> = g.wp.iter().map(|v| sorted(v)).collect();
    // nb 個の置換
    fn perms(n: usize) -> Vec<Vec<usize>> {
        if n == 0 {
            return vec![vec![]];
        }
        let mut res = vec![];
        for p in perms(n - 1) {
            for i in 0..n {
                let mut q = p.clone();
                q.insert(i, n - 1);
                res.push(q);
            }
        }
        res
    }
    let all = perms(nb);
    let mut res = vec![];
    for phi in &ph {
        let img = |v: &Vec<usize>| {
            let mut x: Vec<usize> = v.iter().map(|&e| phi[e]).collect();
            x.sort();
            x
        };
        if img(&g.w) != wsort {
            continue;
        }
        let iw: Vec<Vec<usize>> = g.wp.iter().map(|v| img(v)).collect();
        for pi in &all {
            if (0..nb).all(|b| iw[b] == wps[pi[b]]) {
                for sw in 0..(1u32 << nb) {
                    res.push(Sym { phi: phi.clone(), perm: pi.clone(), swap: sw });
                }
            }
        }
    }
    res
}

fn map_mask(phi: &[usize], m: u64) -> u64 {
    bits(m).iter().fold(0u64, |s, &x| s | 1u64 << phi[x])
}

fn apply_sym(sy: &Sym, row: &[u64]) -> Vec<u64> {
    let mut r = vec![0u64; row.len()];
    for b in 0..row.len() / 2 {
        for be in 0..2 {
            let nbe = be ^ ((sy.swap >> b & 1) as usize);
            r[2 * sy.perm[b] + nbe] = map_mask(&sy.phi, row[2 * b + be]);
        }
    }
    r
}

// canon_half の速い版: 単位元を含む像だけを候補にする
fn canon_half_fast(g: &Cfg, wp: &[usize], a: u64, b: u64) -> (usize, usize) {
    let mut best = (u128::MAX, 0, 0);
    for x in bits(a) {
        let t = g.inv[x];
        let ta = g.tr(a, t);
        for &w in wp {
            let tw = g.mul[t][w];
            let v = enc(ta, g.tr(b, tw));
            if v < best.0 {
                best = (v, t, tw);
            }
        }
    }
    for y in bits(b) {
        let tw = g.inv[y];
        let tb = g.tr(b, tw);
        for &w in wp {
            let t = g.mul[tw][g.inv[w]];
            let v = enc(g.tr(a, t), tb);
            if v < best.0 {
                best = (v, t, tw);
            }
        }
    }
    (best.1, best.2)
}

fn canon_row1(g: &Cfg, row: &[u64]) -> (Vec<u64>, Vec<(usize, usize)>) {
    let mut r = row.to_vec();
    let mut ts = vec![];
    for b in 0..row.len() / 2 {
        let (t1, t2) = canon_half_fast(g, &g.wp[b], r[2 * b], r[2 * b + 1]);
        r[2 * b] = g.tr(r[2 * b], t1);
        r[2 * b + 1] = g.tr(r[2 * b + 1], t2);
        ts.push((t1, t2));
    }
    (r, ts)
}

// 軌道の最小代表、軌道の大きさ、最小を与える対称と平行移動
fn orbit_canon(g: &Cfg, syms: &[Sym], row: &[u64]) -> (Vec<u64>, usize, usize, Vec<(usize, usize)>) {
    let mut best: Option<(Vec<u64>, usize, Vec<(usize, usize)>)> = None;
    let mut seen = std::collections::HashSet::new();
    for (i, sy) in syms.iter().enumerate() {
        let (r, ts) = canon_row1(g, &apply_sym(sy, row));
        let better = match &best {
            None => true,
            Some((b, _, _)) => r < *b,
        };
        if better {
            best = Some((r.clone(), i, ts));
        }
        seen.insert(r);
    }
    let (b, i, ts) = best.unwrap();
    (b, seen.len(), i, ts)
}

// 代表か(どの像も row より小さくない)。小さい像が出たらすぐ false
fn is_rep(g: &Cfg, syms: &[Sym], row: &[u64]) -> bool {
    for sy in syms {
        let (r, _) = canon_row1(g, &apply_sym(sy, row));
        if r[..] < *row {
            return false;
        }
    }
    true
}

fn apply_full(g: &Cfg, sy: &Sym, ts: &[(usize, usize)], row: &[u64]) -> Vec<u64> {
    let mut r = apply_sym(sy, row);
    for b in 0..r.len() / 2 {
        r[2 * b] = g.tr(r[2 * b], ts[b].0);
        r[2 * b + 1] = g.tr(r[2 * b + 1], ts[b].1);
    }
    r
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args[1].as_str();
    let g = parse_cfg(&args[2]);
    match mode {
        "row1" => {
            // row1 cfg [out.rows1]
            let t0 = Instant::now();
            let rows = row1_only(&g);
            if let Some(o) = args.get(3) {
                let mut f = BufWriter::new(fs::File::create(o).unwrap());
                for r in &rows {
                    writeln!(f, "{}", hexs(r)).unwrap();
                }
                f.flush().unwrap();
            }
            println!("ROW1 {} rows1(up to column translation) = {} ({:.1}s)", args[2], rows.len(), t0.elapsed().as_secs_f64());
        }
        "row1sym" => {
            // row1sym cfg in.rows1 out.reps : 対称で割った代表(out.reps)と軌道の大きさ(out.reps.size)
            let rows: Vec<Vec<u64>> = fs::read_to_string(&args[3]).unwrap().lines().map(parse_hex_line).collect();
            let syms = sym_group(&g);
            let t0 = Instant::now();
            let mut f = BufWriter::new(fs::File::create(&args[4]).unwrap());
            let mut fs_ = BufWriter::new(fs::File::create(format!("{}.size", args[4])).unwrap());
            let (mut nrep, mut tot, mut notin) = (0usize, 0usize, 0usize);
            let set: std::collections::HashSet<Vec<u64>> = rows.iter().cloned().collect();
            let mut nfull = 0usize;
            for (i, r) in rows.iter().enumerate() {
                // 1000 行に 1 行は軌道を全部計算して、最小代表が一覧にあるかを確かめる
                if i % 1000 == 0 {
                    let (c, _, _, _) = orbit_canon(&g, &syms, r);
                    nfull += 1;
                    if !set.contains(&c) {
                        notin += 1;
                    }
                    assert_eq!(c == *r, is_rep(&g, &syms, r));
                }
                if !is_rep(&g, &syms, r) {
                    continue;
                }
                let (c, sz, _, _) = orbit_canon(&g, &syms, r);
                if !set.contains(&c) {
                    notin += 1;
                }
                if c == *r {
                    nrep += 1;
                    tot += sz;
                    writeln!(f, "{}", hexs(r)).unwrap();
                    writeln!(fs_, "{}", sz).unwrap();
                }
            }
            f.flush().unwrap();
            fs_.flush().unwrap();
            println!("ROW1SYM {} syms={} rows={} reps={} sum_orbit_sizes={} canon_not_in_list={} sampled_full={} ({:.1}s)", args[3], syms.len(), rows.len(), nrep, tot, notin, nfull, t0.elapsed().as_secs_f64());
        }
        "row2" => {
            // row2 cfg in.rows1 out.pairs start end : 再開可能(out.pairs.done)
            let rows: Vec<Vec<u64>> = fs::read_to_string(&args[3]).unwrap().lines().map(parse_hex_line).collect();
            let start: usize = args.get(5).map(|s| s.parse().unwrap()).unwrap_or(0);
            let end: usize = args.get(6).map(|s| s.parse().unwrap()).unwrap_or(rows.len()).min(rows.len());
            let pp = args[4].clone();
            let dp = format!("{}.done", pp);
            let mut done = std::collections::HashSet::new();
            for l in fs::read_to_string(&dp).unwrap_or_default().lines() {
                if let Some(i) = l.split_whitespace().next() {
                    done.insert(i.parse::<usize>().unwrap());
                }
            }
            // 書きかけの行を捨てる
            let keep: Vec<String> = fs::read_to_string(&pp).unwrap_or_default().lines()
                .filter(|l| l.split(';').next().and_then(|x| x.trim().parse::<usize>().ok()).map_or(false, |i| done.contains(&i)))
                .map(|s| s.to_string()).collect();
            fs::write(&pp, keep.iter().map(|s| format!("{}\n", s)).collect::<String>()).unwrap();
            let mut pf = fs::OpenOptions::new().create(true).append(true).open(&pp).unwrap();
            let mut df = fs::OpenOptions::new().create(true).append(true).open(&dp).unwrap();
            let t0 = Instant::now();
            let (mut np, mut nr, mut vf) = (0u64, 0u64, 0u64);
            for i in start..end {
                if done.contains(&i) {
                    continue;
                }
                let (r2s, sizes) = row2_for(&g, &rows[i], true);
                let mut buf = String::new();
                for r2 in &r2s {
                    if !verify_pair(&g, &rows[i], r2) {
                        vf += 1;
                    }
                    buf.push_str(&format!("{} ; {} | {}\n", i, hexs(&rows[i]), hexs(r2)));
                }
                pf.write_all(buf.as_bytes()).unwrap();
                pf.flush().unwrap();
                writeln!(df, "{} {} {:?}", i, r2s.len(), sizes).unwrap();
                df.flush().unwrap();
                np += r2s.len() as u64;
                nr += 1;
            }
            println!("ROW2 {} rows {}..{} new_done={} new_pairs={} verify_fail={} ({:.1}s)", args[3], start, end, nr, np, vf, t0.elapsed().as_secs_f64());
        }
        "pairs" => {
            let t0 = Instant::now();
            let lists = enum_all_blocks(&g);
            let sols = combine(&lists, full_key(&g));
            let mut f = BufWriter::new(fs::File::create(&args[3]).unwrap());
            let mut bad = 0;
            for s in &sols {
                let (r1, r2) = cells_of(&lists, s);
                if !verify_pair(&g, &r1, &r2) {
                    bad += 1;
                }
                writeln!(f, "{} | {}", hexs(&r1), hexs(&r2)).unwrap();
            }
            f.flush().unwrap();
            println!("PAIRS {} pairs(up to column translation) = {} verify_fail = {} ({:.1}s)", args[2], sols.len(), bad, t0.elapsed().as_secs_f64());
        }
        "row3" => {
            // row3 cfg in.pairs [strongidx]  → in.pairs.done(.sN)
            let strong: Option<usize> = args.get(4).and_then(|s| s.parse().ok());
            let rs: usize = args.get(5).map(|s| s.parse().unwrap()).unwrap_or(0);
            let re: usize = args.get(6).map(|s| s.parse().unwrap()).unwrap_or(usize::MAX);
            let forb = match strong {
                Some(i) => Cfg::mask(&g.w3[i]),
                None => Cfg::mask(&g.z),
            };
            let txt = fs::read_to_string(&args[3]).unwrap();
            let done_path = match strong {
                Some(i) => format!("{}.r3s{}", args[3], i),
                None => format!("{}.r3", args[3]),
            };
            let done_txt = fs::read_to_string(&done_path).unwrap_or_default();
            let mut done = std::collections::HashSet::new();
            for l in done_txt.lines() {
                if l.starts_with(' ') {
                    continue;
                }
                if let Some(i) = l.split_whitespace().next() {
                    done.insert(i.parse::<usize>().unwrap());
                }
            }
            let mut df = fs::OpenOptions::new().create(true).append(true).open(&done_path).unwrap();
            let t0 = Instant::now();
            let (mut tot, mut nd, mut vf) = (0u64, 0usize, 0u64);
            for (i, l) in txt.lines().enumerate() {
                if done.contains(&i) || i < rs || i >= re {
                    continue;
                }
                let mut sp = strip_idx(l).split('|');
                let r1 = parse_hex_line(sp.next().unwrap());
                let r2 = parse_hex_line(sp.next().unwrap());
                let mut r3 = Row3::new(&g, &r1, &r2, forb, strong.is_some());
                r3.dfs(0);
                for s in &r3.sols {
                    if !verify_row3(&g, &r1, &r2, s, strong.map(|i| &g.w3[i][..])) {
                        vf += 1;
                    }
                    writeln!(df, "  sol {} : {}", i, hexs(s)).unwrap();
                }
                writeln!(df, "{} {} {}", i, r3.nsol, r3.nodes).unwrap();
                df.flush().unwrap();
                tot += r3.nsol;
                nd += 1;
            }
            println!("ROW3 {} new_done={} new_sols={} verify_fail={} ({:.1}s)", args[3], nd, tot, vf, t0.elapsed().as_secs_f64());
        }
        "ctrl" => {
            let txt = fs::read_to_string(&args[3]).unwrap();
            let mut rows = vec![];
            for l in txt.lines() {
                if l.trim().is_empty() {
                    continue;
                }
                rows.push(parse_hex_line(l));
            }
            let (mut r1, mut r2, mut r3) = (rows[0].clone(), rows[1].clone(), rows[2].clone());
            let ok0 = verify_pair(&g, &r1, &r2);
            let ok3 = verify_row3(&g, &r1, &r2, &r3, g.w3.first().map(|v| &v[..]));
            let nb = g.wp.len();
            for b in 0..nb {
                let (t1, t2) = canon_block(&g, &g.wp[b], r1[2 * b], r1[2 * b + 1], r2[2 * b], r2[2 * b + 1]);
                for r in [&mut r1, &mut r2, &mut r3] {
                    r[2 * b] = g.tr(r[2 * b], t1);
                    r[2 * b + 1] = g.tr(r[2 * b + 1], t2);
                }
            }
            let ok1 = verify_pair(&g, &r1, &r2);
            let lists = enum_all_blocks(&g);
            let sols = combine(&lists, full_key(&g));
            let mut found = false;
            let mut bad = 0;
            for s in &sols {
                let (a, b) = cells_of(&lists, s);
                if !verify_pair(&g, &a, &b) {
                    bad += 1;
                }
                if a == r1 && b == r2 {
                    found = true;
                }
            }
            let mut r3w = Row3::new(&g, &r1, &r2, Cfg::mask(&g.z), false);
            r3w.dfs(0);
            let f3w = r3w.sols.iter().any(|s| *s == r3);
            let (mut ns, mut f3s) = (0, false);
            if !g.w3.is_empty() {
                let mut r3s = Row3::new(&g, &r1, &r2, Cfg::mask(&g.w3[0]), true);
                r3s.dfs(0);
                ns = r3s.nsol;
                f3s = r3s.sols.iter().any(|s| *s == r3);
            }
            // 第 2 の道筋: 行 1(半ブロックの正規形)→ 行 2(補完の半分照合)→ 行 3
            let (mut q1, mut q2, mut q3) = (rows[0].clone(), rows[1].clone(), rows[2].clone());
            for b in 0..nb {
                let (t1, t2) = canon_half(&g, &g.wp[b], q1[2 * b], q1[2 * b + 1]);
                for r in [&mut q1, &mut q2, &mut q3] {
                    r[2 * b] = g.tr(r[2 * b], t1);
                    r[2 * b + 1] = g.tr(r[2 * b + 1], t2);
                }
            }
            let syms = sym_group(&g);
            {
                let (_, _, si, ts) = orbit_canon(&g, &syms, &q1);
                q1 = apply_full(&g, &syms[si], &ts, &q1);
                q2 = apply_full(&g, &syms[si], &ts, &q2);
                q3 = apply_full(&g, &syms[si], &ts, &q3);
            }
            {
                let (wc, _) = g.cosets(&g.w);
                let a = q1[0];
                let ca = bits(a).iter().fold(0u64, |s, &x| s | 1 << wc[x]);
                let k0 = (0..g.ng / g.w.len()).find(|k| ca >> k & 1 == 0);
                let (side, cw) = match k0 {
                    Some(k) => (0, k),
                    None => (1, (0..g.ng / g.w.len()).find(|k| bits(q1[1]).iter().all(|&x| wc[x] != *k)).unwrap()),
                };
                let minel = (0..g.ng).find(|&x| wc[x] == cw).unwrap();
                let cell = q2[side];
                let x = bits(cell).into_iter().find(|&x| wc[x] == cw).unwrap();
                let w = g.dif(x, minel);
                for j in 0..q2.len() {
                    q2[j] = g.tr(q2[j], w);
                }
            }
            let r1all = row1_only(&g);
            let r1o: Vec<Vec<u64>> = r1all.iter().filter(|r| orbit_canon(&g, &syms, r).0 == **r).cloned().collect();
            let sumorb: usize = r1o.iter().map(|r| orbit_canon(&g, &syms, r).1).sum();
            let f1 = r1o.iter().any(|r| *r == q1);
            let mut tot2 = 0;
            let mut tot3 = 0;
            let mut f2 = false;
            let mut f3 = false;
            for r in &r1o {
                let (r2s, _) = row2_for(&g, r, true);
                tot2 += r2s.len();
                for r2 in &r2s {
                    if !verify_pair(&g, r, r2) {
                        bad += 1;
                    }
                    let mut q = Row3::new(&g, r, r2, Cfg::mask(&g.z), false);
                    q.dfs(0);
                    tot3 += q.nsol;
                    if *r == q1 && *r2 == q2 {
                        f2 = true;
                        f3 = q.sols.iter().any(|s| *s == q3);
                    }
                }
            }
            println!(
                "CTRL {} real_eq={} real_row3_eq={} canon_eq={} pairs={} verify_fail={} real_pair_found={} row3weak={} real_row3_in_weak={} row3strong={} real_row3_in_strong={} | path2 syms={} row1all={} reps={} sum_orbits={} real_row1_found={} pairs={} real_pair_found={} row3weak_total={} real_row3_found={}",
                args[3], ok0, ok3, ok1, sols.len(), bad, found, r3w.nsol, f3w, ns, f3s, syms.len(), r1all.len(), r1o.len(), sumorb, f1, tot2, f2, tot3, f3
            );
        }
        _ => panic!("mode"),
    }
}
