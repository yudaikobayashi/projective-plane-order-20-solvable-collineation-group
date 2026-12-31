// Independent re-check: difference matrices over a group G of order n <= 20 with n rows.
// Rows r_0 = e, r_1 = id, r_2 = theta, ...; condition: x -> r_f(x)^-1 r_g(x) is a bijection for f != g.
// Row search = exact cover. Items: position x; and for each present row f the label r_f(x)^-1 v. Option (x,v).
// State: for each item the set of live options as a u32 (bit = v for position items, bit = x for label items).
use std::arch::x86_64::*;
use std::collections::BTreeMap;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::time::Instant;

type Row = [u8; 20];

#[derive(Clone)]
struct Group { n: usize, m: Vec<Vec<u8>>, inv: Vec<u8>, name: String }

fn from_table(name: &str, m: Vec<Vec<u8>>) -> Group {
    let n = m.len();
    for a in 0..n { assert!(m[0][a] as usize == a && m[a][0] as usize == a);
        for b in 0..n { for c in 0..n { assert!(m[m[a][b] as usize][c] == m[a][m[b][c] as usize], "assoc"); } } }
    let inv = (0..n).map(|a| (0..n).find(|&b| m[a][b] == 0).expect("inverse") as u8).collect();
    Group { n, m, inv, name: name.to_string() }
}
fn abelian(name: &str, ms: &[usize]) -> Group {
    let n: usize = ms.iter().product();
    let dec = |mut x: usize| { let mut v = vec![]; for &q in ms { v.push(x % q); x /= q; } v };
    let m = (0..n).map(|a| (0..n).map(|b| { let (p, q) = (dec(a), dec(b)); let mut r = 0; for i in (0..ms.len()).rev() { r = r * ms[i] + (p[i] + q[i]) % ms[i]; } r as u8 }).collect()).collect();
    from_table(name, m)
}
// dihedral group of order 2k; element rho^i s^j has label 2i+j; s rho = rho^-1 s
fn dihedral(name: &str, k: usize) -> Group {
    let m = (0..2 * k).map(|a| (0..2 * k).map(|b| { let (i, j, p, q) = (a / 2, a % 2, b / 2, b % 2);
        let e = if j == 0 { (i + p) % k } else { (i + k - p) % k }; (2 * e + (j ^ q)) as u8 }).collect()).collect();
    from_table(name, m)
}
fn alt4() -> Group {
    let mut ps: Vec<[usize; 4]> = vec![];
    for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 { let p = [a, b, c, d]; let mut s = p; s.sort(); if s != [0, 1, 2, 3] { continue; }
        let mut iv = 0; for i in 0..4 { for j in i + 1..4 { if p[i] > p[j] { iv += 1; } } } if iv % 2 == 0 { ps.push(p); } } } } }
    let m = ps.iter().map(|p| ps.iter().map(|q| { let r = [p[q[0]], p[q[1]], p[q[2]], p[q[3]]]; ps.iter().position(|x| *x == r).unwrap() as u8 }).collect()).collect();
    from_table("A4", m)
}
fn group(s: &str) -> Group {
    match s { "D20" => dihedral(s, 10), "D12" => dihedral(s, 6), "D8" => dihedral(s, 4), "A4" => alt4(), "Z5" => abelian(s, &[5]), "Z7" => abelian(s, &[7]), "Z9" => abelian(s, &[9]),
        "Z11" => abelian(s, &[11]), "Z13" => abelian(s, &[13]), "Z3^2" => abelian(s, &[3, 3]), "Z2^4" => abelian(s, &[2, 2, 2, 2]), "Z2^3" => abelian(s, &[2, 2, 2]), "Z2xZ6" => abelian(s, &[2, 6]), "Z2xZ4" => abelian(s, &[2, 4]),
        f => { let mut t = String::new(); File::open(f).unwrap().read_to_string(&mut t).unwrap(); let v: Vec<u8> = t.split_whitespace().map(|x| x.parse().unwrap()).collect(); let n = v[0] as usize;
            from_table(f, (0..n).map(|a| v[1 + a * n..1 + a * n + n].to_vec()).collect()) } }
}
fn automorphisms(g: &Group) -> Vec<(Row, Row)> {
    let n = g.n;
    let close = |gens: &[usize]| { let mut s = vec![0usize]; let mut i = 0; while i < s.len() { for &h in gens { let y = g.m[s[i]][h] as usize; if !s.contains(&y) { s.push(y); } } i += 1; } s };
    let mut gens = vec![]; while close(&gens).len() < n { let s = close(&gens); // greedy: the element giving the largest closure
        let best = (0..n).filter(|x| !s.contains(x)).max_by_key(|&x| { let mut t = gens.clone(); t.push(x); close(&t).len() }).unwrap(); gens.push(best); }
    let k = gens.len(); let mut out = vec![];
    for code in 0..n.pow(k as u32) { let mut c = code; let im: Vec<usize> = (0..k).map(|_| { let r = c % n; c /= n; r }).collect();
        let mut a = [255u8; 20]; a[0] = 0; let mut q = vec![0usize]; let mut i = 0; let mut ok = true;
        while i < q.len() && ok { let x = q[i]; i += 1; for j in 0..k { let y = g.m[x][gens[j]] as usize; let z = g.m[a[x] as usize][im[j]]; if a[y] == 255 { a[y] = z; q.push(y); } else if a[y] != z { ok = false; break; } } }
        if !ok { continue; }
        let mut b = [255u8; 20]; for x in 0..n { b[a[x] as usize] = x as u8; } if (0..n).any(|x| b[x] == 255) { continue; }
        for x in 0..n { for y in 0..n { assert!(a[g.m[x][y] as usize] == g.m[a[x] as usize][a[y] as usize]); } }
        out.push((a, b)); }
    out
}

// ---------- normal forms of 3-row matrices ----------
const PERMS: [[usize; 3]; 6] = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
struct Sym { g: Group, aut: Vec<(Row, Row)>, m: [[u8; 32]; 32], inv: [u8; 32] }
impl Sym {
    fn new(g: &Group) -> Sym { let mut m = [[0u8; 32]; 32]; let mut inv = [0u8; 32]; for a in 0..g.n { inv[a] = g.inv[a]; for b in 0..g.n { m[a][b] = g.m[a][b]; } } Sym { aut: automorphisms(g), g: g.clone(), m, inv } }
    fn order(&self) -> u64 { 6 * self.g.n as u64 * self.aut.len() as u64 }
    // calls f(t) for the 6n normalised forms (before Aut); f returns false to stop
    #[inline] fn forms(&self, th: &Row, mut f: impl FnMut(&Row) -> bool) -> bool {
        let n = self.g.n; let mut r = [[0u8; 20]; 3]; for x in 0..n { r[1][x] = x as u8; r[2][x] = th[x]; }
        for p in PERMS.iter() {
            let (mut b, mut c) = ([0u8; 20], [0u8; 20]);
            for x in 0..n { let q = &self.m[self.inv[r[p[0]][x] as usize & 31] as usize & 31]; b[x] = q[r[p[1]][x] as usize & 31]; c[x] = q[r[p[2]][x] as usize & 31]; }
            for e in 0..n { let (u, v) = (self.inv[b[e] as usize & 31] as usize & 31, self.inv[c[e] as usize & 31] as usize & 31); let mut t = [0u8; 20];
                for x in 0..n { t[self.m[b[x] as usize & 31][u] as usize] = self.m[c[x] as usize & 31][v]; }
                if !f(&t) { return false; } } }
        true
    }
    // Some(stabiliser order) if th is the lexicographic minimum of its images
    fn is_min(&self, th: &Row) -> Option<u32> {
        let n = self.g.n; let mut stab = 0;
        let ok = self.forms(th, |t| { for (a, ai) in &self.aut { let mut z = 1; while z < n { let y = a[t[ai[z] as usize] as usize]; if y != th[z] { if y < th[z] { return false; } break; } z += 1; } if z == n { stab += 1; } } true });
        if ok { Some(stab) } else { None }
    }
    fn canon(&self, th: &Row) -> (Row, u32) { let n = self.g.n; let mut best = [255u8; 20]; let mut c = 0;
        self.forms(th, |t| { for (a, ai) in &self.aut { let mut y = [0u8; 20]; for z in 0..n { y[z] = a[t[ai[z] as usize] as usize]; } if y < best { best = y; c = 1; } else if y == best { c += 1; } } true }); (best, c) }
    fn images(&self, th: &Row) -> std::collections::BTreeSet<Row> { let n = self.g.n; let mut s = std::collections::BTreeSet::new(); self.forms(th, |t| { for (a, ai) in &self.aut { let mut y = [0u8; 20]; for z in 0..n { y[z] = a[t[ai[z] as usize] as usize]; } s.insert(y); } true }); s }
}

// ---------- row search ----------
struct Ctx<'a, const NV: usize> { kill: Vec<[__m512i; NV]>, cov: Vec<[u16; NV]>, opt: Vec<[u16; 32]>, n: usize, sol: [u16; 20], nodes: u64, f: &'a mut dyn FnMut(&Row) }
impl<'a, const NV: usize> Ctx<'a, NV> {
    #[target_feature(enable = "avx512f,avx512bw,avx512vpopcntdq,avx512vl")]
    unsafe fn dfs(&mut self, st: &[__m512i; NV], act: &[u16; NV], depth: usize) {
        self.nodes += 1;
        if depth == self.n { let mut ph = [0u8; 20]; for &o in &self.sol[..self.n] { ph[o as usize / self.n] = (o as usize % self.n) as u8; } (self.f)(&ph); return; }
        let big = _mm512_set1_epi32(99); let mut c = [big; NV]; let mut mn = big;
        for i in 0..NV { c[i] = _mm512_mask_popcnt_epi32(big, act[i], st[i]); mn = _mm512_min_epu32(mn, c[i]); }
        let m = _mm512_reduce_min_epu32(mn); if m == 0 { return; }
        let mv = _mm512_set1_epi32(m as i32); let mut it = 0;
        for i in 0..NV { let k = _mm512_cmpeq_epi32_mask(c[i], mv); if k != 0 { it = i * 16 + k.trailing_zeros() as usize; break; } }
        let mut bits = *(st.as_ptr() as *const u32).add(it);
        while bits != 0 { let b = bits.trailing_zeros() as usize; bits &= bits - 1; let o = *self.opt.get_unchecked(it).get_unchecked(b) as usize;
            self.sol[depth] = o as u16; let mut s2 = *st; let mut a2 = *act; let k = self.kill.get_unchecked(o); let cv = self.cov.get_unchecked(o);
            for i in 0..NV { s2[i] = _mm512_andnot_si512(k[i], st[i]); a2[i] = act[i] & !cv[i]; }
            self.dfs(&s2, &a2, depth + 1); }
    }
}
fn search_nv<const NV: usize>(g: &Group, rows: &[Row], fixed: &[(usize, usize)], f: &mut dyn FnMut(&Row)) -> u64 {
    let n = g.n; let nf = rows.len() + 1; assert!(nf * n <= NV * 16);
    let zero = [[0u32; 16]; NV];
    let items = |x: usize, v: usize| -> Vec<(usize, usize)> { let mut r = vec![(x, v)]; for (k, row) in rows.iter().enumerate() { r.push(((k + 1) * n + g.m[g.inv[row[x] as usize] as usize][v] as usize, x)); } r };
    let mut im = vec![zero; nf * n]; let mut opt = vec![[0u16; 32]; NV * 16]; let mut all = zero;
    let its: Vec<Vec<(usize, usize)>> = (0..n * n).map(|o| items(o / n, o % n)).collect();
    for o in 0..n * n { for &(i, b) in &its[o] { opt[i][b] = o as u16; all[i / 16][i % 16] |= 1 << b; for &(j, c) in &its[o] { im[i][j / 16][j % 16] |= 1 << c; } } }
    let ld = |a: &[[u32; 16]; NV]| -> [__m512i; NV] { unsafe { std::array::from_fn(|i| std::mem::transmute::<[u32; 16], __m512i>(a[i])) } };
    let mut kill = Vec::with_capacity(n * n); let mut cov = Vec::with_capacity(n * n);
    for o in 0..n * n { let mut k = zero; let mut c = [0u16; NV]; for &(i, _) in &its[o] { c[i / 16] |= 1 << (i % 16); for p in 0..NV { for q in 0..16 { k[p][q] |= im[i][p][q]; } } } kill.push(ld(&k)); cov.push(c); }
    let mut act = [0u16; NV]; for i in 0..nf * n { act[i / 16] |= 1 << (i % 16); }
    let mut st = all; let mut sol = [0u16; 20]; let mut used = [0u16; NV];
    for (d, &(x, v)) in fixed.iter().enumerate() { let o = x * n + v; for p in 0..NV { if cov[o][p] & used[p] != 0 { return 0; } } // incompatible fixed cells
        let k: [[u32; 16]; NV] = unsafe { std::array::from_fn(|i| std::mem::transmute::<__m512i, [u32; 16]>(kill[o][i])) };
        for p in 0..NV { used[p] |= cov[o][p]; act[p] &= !cov[o][p]; for q in 0..16 { st[p][q] &= !k[p][q]; } } sol[d] = o as u16; }
    let s = ld(&st); let mut c = Ctx::<NV> { kill, cov, opt, n, sol, nodes: 0, f };
    unsafe { c.dfs(&s, &act, fixed.len()); } c.nodes
}
fn search(g: &Group, rows: &[Row], fixed: &[(usize, usize)], f: &mut dyn FnMut(&Row)) -> u64 {
    let nv = ((rows.len() + 1) * g.n + 15) / 16;
    macro_rules! d { ($($k:literal)*) => { match nv { $($k => search_nv::<$k>(g, rows, fixed, f),)* _ => panic!("nv") } } }
    d!(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26)
}
fn is_dm(g: &Group, rows: &[Row]) -> bool { let n = g.n; for i in 0..rows.len() { for j in 0..rows.len() { if i != j { let mut s = 0u32; for x in 0..n { s |= 1 << g.m[g.inv[rows[i][x] as usize] as usize][rows[j][x] as usize]; } if s != (1u32 << n) - 1 { return false; } } } } true }

// first uncovered cell in the chosen order. mode 1: smallest column, smallest value. mode 0: largest column, largest value.
fn cell(g: &Group, rows: &[Row], mode: u32) -> Option<(usize, usize)> { let n = g.n; for a in 1..n { let x = if mode == 1 { a } else { n - a }; let mut s = 0u32; for r in rows { assert!(s >> r[x] & 1 == 0, "column repeats a value"); s |= 1 << r[x]; }
        for b in 0..n { let v = if mode == 1 { b } else { n - 1 - b }; if s >> v & 1 == 0 { return Some((x, v)); } } } None }
// lev[k] = number of k-row matrices reached; returns true when an n-row matrix is reached
fn extend(g: &Group, rows: &mut Vec<Row>, mode: u32, lev: &mut Vec<u64>, nodes: &mut u64) -> bool {
    let k = rows.len(); let Some(c) = cell(g, rows, mode) else { assert!(k == g.n && is_dm(g, rows)); return true; };
    let mut s = vec![]; *nodes += search(g, rows, &[(0, 0), c], &mut |r| s.push(*r)); lev[k + 1] += s.len() as u64;
    for r in s { rows.push(r); debug_assert!(is_dm(g, rows)); if k + 1 >= 5 { assert!(is_dm(g, rows)); } let z = extend(g, rows, mode, lev, nodes); if z { return true; } rows.pop(); }
    false
}
fn base(g: &Group, th: Row) -> Vec<Row> { let mut id = [0u8; 20]; for x in 0..g.n { id[x] = x as u8; } vec![[0u8; 20], id, th] }
fn read_reps(p: &str) -> Vec<(Row, u32)> { let mut b = vec![]; File::open(p).unwrap().read_to_end(&mut b).unwrap(); assert!(b.len() % 32 == 0); b.chunks(32).map(|c| { let mut r = [0u8; 20]; r.copy_from_slice(&c[..20]); (r, u32::from_le_bytes([c[28], c[29], c[30], c[31]])) }).collect() }
fn write_reps(p: &str, v: &[(Row, u32)]) { let mut f = std::io::BufWriter::new(File::create(p).unwrap()); for (r, s) in v { let mut c = [0u8; 32]; c[..20].copy_from_slice(r); c[28..].copy_from_slice(&s.to_le_bytes()); f.write_all(&c).unwrap(); } f.flush().unwrap(); }

// complete lines of a log (the last line counts only with its newline); a torn tail is cut off
fn done_lines(p: &str) -> Vec<String> { let mut b = vec![]; if let Ok(mut f) = File::open(p) { f.read_to_end(&mut b).unwrap(); } let k = b.iter().rposition(|&c| c == b'\n').map_or(0, |x| x + 1);
    if k < b.len() { OpenOptions::new().write(true).open(p).unwrap().set_len(k as u64).unwrap(); } BufReader::new(&b[..k]).lines().map(|l| l.unwrap()).filter(|l| l.ends_with(" ok")).collect() }
fn lock(p: &str) -> File { use std::os::windows::fs::OpenOptionsExt; match OpenOptions::new().write(true).create(true).truncate(false).share_mode(0).open(p) { Ok(f) => f, Err(_) => { println!("locked: {p}"); std::process::exit(4) } } }

// ---------- two slices ----------
// Rows 4 and 5 are looked for as a pair: c1 = first free cell, c2 = next free cell of the SAME column. A matrix with n rows has exactly one
// row through c1 and one through c2; they differ (same column, different values) and are orthogonal. A, B = all rows through c1, c2 that are
// orthogonal to rows 1..3; every orthogonal pair of A x B is extended with `extend`. lev[4] = |A|, lev[5] = number of orthogonal pairs:
// the same numbers as in the one-slice search, because there row 5 runs through c2 as well.
fn orthogonal(g: &Sym, p: &Row, q: &Row) -> bool { let n = g.g.n; let mut s = 0u32; for x in 0..n { let b = 1u32 << (g.m[g.inv[p[x] as usize & 31] as usize & 31][q[x] as usize & 31] & 31); if s & b != 0 { return false; } s |= b; } true }
fn extend2(sy: &Sym, rows: &mut Vec<Row>, mode: u32, lev: &mut Vec<u64>, nodes: &mut u64) -> bool {
    let g = &sy.g; let n = g.n; assert!(rows.len() == 3 && n >= 5);
    let (x, v1) = cell(g, rows, mode).unwrap(); let free: Vec<usize> = (0..n).map(|b| if mode == 1 { b } else { n - 1 - b }).filter(|&v| rows.iter().all(|r| r[x] as usize != v)).collect();
    assert!(free[0] == v1 && free.len() == n - 3); let v2 = free[1];
    let mut a = vec![]; *nodes += search(g, rows, &[(0, 0), (x, v1)], &mut |r| a.push(*r)); lev[4] += a.len() as u64; if a.is_empty() { return false; }
    let mut b = vec![]; *nodes += search(g, rows, &[(0, 0), (x, v2)], &mut |r| b.push(*r));
    for p in &a { for q in &b { if !orthogonal(sy, p, q) { continue; } lev[5] += 1; rows.push(*p); rows.push(*q); assert!(is_dm(g, rows)); if extend(g, rows, mode, lev, nodes) { return true; } rows.truncate(3); } }
    false
}
struct Res { lev: Vec<u64>, mx: usize, nodes: u64, full: Option<Vec<Row>> }
fn do_class(sy: &Sym, th: Row, method: u32, mode: u32) -> Res { let g = &sy.g; let n = g.n; let mut rows = base(g, th); assert!(th[0] == 0 && is_dm(g, &rows), "input"); let mut lev = vec![0u64; n + 2]; lev[3] = 1; let mut nodes = 0;
    let z = if method == 2 { extend2(sy, &mut rows, mode, &mut lev, &mut nodes) } else { extend(g, &mut rows, mode, &mut lev, &mut nodes) };
    let mx = (3..=n).rev().find(|&k| lev[k] > 0).unwrap(); if z { assert!(rows.len() == n && mx == n && is_dm(g, &rows)); } Res { lev, mx, nodes, full: if z { Some(rows) } else { None } } }
// log line: C class row4 row5 maxrows nodes complete ok
fn line(i: usize, r: &Res) -> String { format!("C {i} {} {} {} {} {} ok", r.lev[4], r.lev[5], r.mx, r.nodes, r.full.is_some() as u8) }
fn parse(l: &str) -> Option<[u64; 6]> { let w: Vec<&str> = l.split(' ').collect(); if w.len() != 8 || w[0] != "C" || w[7] != "ok" { return None; } let mut o = [0; 6]; for k in 0..6 { o[k] = w[k + 1].parse().ok()?; } Some(o) }
fn unix() -> u64 { std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs() }
fn rec(f: &mut File, i: usize) -> Row { let mut c = [0u8; 32]; f.seek(SeekFrom::Start(i as u64 * 32)).unwrap(); f.read_exact(&mut c).unwrap(); let mut r = [0u8; 20]; r.copy_from_slice(&c[..20]); r }
fn append(p: &str, t: &str) { OpenOptions::new().create(true).append(true).open(p).unwrap().write_all(t.as_bytes()).unwrap(); }
// f(line) for every line that ends in a newline; returns the length of that part of the file
fn each_line(p: &str, mut f: impl FnMut(&str)) -> u64 { let Ok(h) = File::open(p) else { return 0 }; let mut h = BufReader::with_capacity(1 << 20, h); let mut b = vec![]; let mut k = 0; loop { b.clear(); let m = h.read_until(b'\n', &mut b).unwrap(); if m == 0 || b[m - 1] != b'\n' { return k; } k += m as u64; if let Ok(s) = std::str::from_utf8(&b[..m - 1]) { f(s); } } }

fn main() {
    let a: Vec<String> = std::env::args().collect(); let g = group(&a[2]); let n = g.n; let t0 = Instant::now();
    match a[1].as_str() {
        // enum G outprefix part nparts : all normalised orthomorphisms; class representatives; one log line per task
        "enum" => { let (pre, part, np): (&str, usize, usize) = (&a[3], a[4].parse().unwrap(), a[5].parse().unwrap()); let sy = Sym::new(&g); let _l = lock(&format!("{pre}.lock{part}"));
            let log = format!("{pre}.enum{part}.log"); let done: Vec<String> = done_lines(&log).iter().map(|l| l.split(' ').take(3).collect::<Vec<_>>().join(" ")).collect();
            let mut lf = OpenOptions::new().create(true).append(true).open(&log).unwrap(); let b = base(&g, [0; 20]); let mut k = 0;
            for v1 in 1..n { for v2 in 1..n { k += 1; if k % np != part { continue; } if done.contains(&format!("T {v1} {v2}")) { continue; } if std::path::Path::new(&format!("{pre}.STOP")).exists() { println!("enum part {part}: stopped by STOP"); return; }
                let mut cnt = 0u64; let mut reps = vec![]; let nodes = search(&g, &b[..2], &[(0, 0), (1, v1), (2, v2)], &mut |t| { cnt += 1; if let Some(s) = sy.is_min(t) { reps.push((*t, s)); } });
                write_reps(&format!("{pre}.t{v1}_{v2}.bin"), &reps); writeln!(lf, "T {v1} {v2} count {cnt} reps {} nodes {nodes} t {:.0} ok", reps.len(), t0.elapsed().as_secs_f64()).unwrap(); } }
            println!("enum part {part} finished"); }
        // merge G outprefix : collect tasks, sort, check total
        "merge" => { let pre = &a[3]; let sy = Sym::new(&g); let mut tot = 0u64; let mut nt = 0; let mut nodes = 0u64; let mut part = 0; while std::path::Path::new(&format!("{pre}.enum{part}.log")).exists() { for l in done_lines(&format!("{pre}.enum{part}.log")) { let w: Vec<&str> = l.split(' ').collect(); tot += w[4].parse::<u64>().unwrap(); nodes += w[8].parse::<u64>().unwrap(); nt += 1; } part += 1; }
            let mut v = vec![]; for v1 in 1..n { for v2 in 1..n { v.extend(read_reps(&format!("{pre}.t{v1}_{v2}.bin"))); } } v.sort(); let l = v.len(); v.dedup(); assert!(l == v.len());
            let w = sy.order(); let mut h = BTreeMap::new(); let mut s = 0u64; for (_, t) in &v { *h.entry(*t).or_insert(0u64) += 1; assert!(w % *t as u64 == 0); s += w / *t as u64; }
            write_reps(&format!("{pre}.reps"), &v); println!("{} tasks {nt}/{} |Aut|={} |W|={w} orthomorphisms={tot} classes={l} sum of orbit sizes={s} equal={} nodes={nodes} stabilisers={h:?}", g.name, (n - 1) * (n - 1), sy.aut.len(), s == tot); }
        // run G reps method cellmode part nparts outdir : one line per class, resumable, stops when outdir/STOP exists
        "run" => { let mut rf = File::open(&a[3]).unwrap(); let nr = (rf.metadata().unwrap().len() / 32) as usize; let (method, mode): (u32, u32) = (a[4].parse().unwrap(), a[5].parse().unwrap()); let (part, np): (usize, usize) = (a[6].parse().unwrap(), a[7].parse().unwrap()); let d = &a[8]; assert!(part < np && (method == 1 || method == 2));
            let _l = lock(&format!("{d}/part{part}.lock")); let log = format!("{d}/part{part}.log"); let head = format!("# G={} classes={nr} method={method} cellmode={mode} part={part} nparts={np}", a[2]); let sy = Sym::new(&g);
            let mut done = vec![false; nr]; let mut c0 = 0u64; let mut first = true; let len = each_line(&log, |l| { if first { assert!(l == head, "log was made with other parameters"); first = false; } if let Some(o) = parse(l) { let i = o[0] as usize; assert!(i < nr && i % np == part); if !done[i] { done[i] = true; c0 += 1; } } });
            if std::path::Path::new(&log).exists() { OpenOptions::new().write(true).open(&log).unwrap().set_len(len).unwrap(); } let mut lf = OpenOptions::new().create(true).append(true).open(&log).unwrap(); if len == 0 { writeln!(lf, "{head}").unwrap(); }
            writeln!(lf, "# start pid={} done={c0} time={}", std::process::id(), unix()).unwrap();
            for i in (part..nr).step_by(np) { if done[i] { continue; } if std::path::Path::new(&format!("{d}/STOP")).exists() { writeln!(lf, "# stopped by STOP").unwrap(); println!("part {part}: stopped by STOP"); return; }
                let r = do_class(&sy, rec(&mut rf, i), method, mode);
                if r.mx >= 5 { append(&format!("{d}/ext{part}.txt"), &format!("class {i} rows4.. {:?} max {} nodes {}\n", &r.lev[4..=(r.mx + 1).min(n)], r.mx, r.nodes)); }
                if let Some(m) = &r.full { let mut t = format!("class {i} group {} rows {n} (every pair of rows checked)\n", a[2]); for w in m { t += &w[..n].iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" "); t.push('\n'); } append(&format!("{d}/COMPLETE{part}.txt"), &t); }
                lf.write_all((line(i, &r) + "\n").as_bytes()).unwrap(); }
            writeln!(lf, "# finished").unwrap(); println!("part {part}/{np} finished {:.0}s", t0.elapsed().as_secs_f64()); }
        // list G reps method cellmode indexfile : the same lines on stdout for chosen classes
        "list" => { let mut rf = File::open(&a[3]).unwrap(); let sy = Sym::new(&g); let mut t = String::new(); File::open(&a[6]).unwrap().read_to_string(&mut t).unwrap(); let mut nn = 0u64; let mut k = 0;
            for w in t.split_whitespace() { let i: usize = w.parse().unwrap(); let r = do_class(&sy, rec(&mut rf, i), a[4].parse().unwrap(), a[5].parse().unwrap()); println!("{}", line(i, &r)); nn += r.nodes; k += 1; }
            let s = t0.elapsed().as_secs_f64(); println!("# {k} classes {nn} nodes {s:.1}s {:.3e} nodes/s {:.2} ms/class", nn as f64 / s, 1e3 * s / k as f64); }
        // status G outdir : one line of progress
        "status" => { let d = &a[3]; let (mut nr, mut np, mut p) = (0usize, 1usize, 0usize); let mut done: Vec<bool> = vec![]; let (mut c, mut dup, mut s4, mut s5, mut nd, mut full, mut five) = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64, 0u64); let mut h = [0u64; 21]; let mut rate = 0f64; let mut fin = 0;
            while p < np { let mut since = 0u64; let mut st = 0u64; let mut live = false; let f = format!("{d}/part{p}.log");
                each_line(&f, |l| { if l.starts_with("# G=") { let get = |k: &str| l.split(k).nth(1).unwrap().split(' ').next().unwrap().parse::<usize>().unwrap(); if nr == 0 { nr = get(" classes="); np = get(" nparts="); done = vec![false; nr]; } assert!(nr == get(" classes=") && np == get(" nparts=")); }
                    else if l.starts_with("# start") { st = l.split("time=").nth(1).unwrap().parse().unwrap(); since = 0; live = true; } else if l.starts_with("# stopped") { live = false; } else if l.starts_with("# finished") { live = false; fin += 1; }
                    else if let Some(o) = parse(l) { let i = o[0] as usize; if done[i] { dup += 1; } else { done[i] = true; c += 1; since += 1; s4 += o[1]; s5 += o[2]; h[o[3] as usize] += 1; nd += o[4]; full += o[5]; if o[3] >= 5 { five += 1; } } } });
                if live { rate += since as f64 / (unix().max(st + 1) - st) as f64; } p += 1; }
            if nr == 0 { println!("no log in {d}"); return; } let left = (nr as u64 - c) as f64 / rate / 3600.0; let hs: Vec<String> = (0..21).filter(|&k| h[k] > 0).map(|k| format!("{k}:{}", h[k])).collect();
            println!("{c}/{nr} classes ({:.3}%) rate {rate:.1}/s left {left:.1} h | row4 {s4} row5 {s5} maxrows {{{}}} classes>=5rows {five} reaching {n} rows {full} | nodes {nd} dup {dup} parts finished {fin}/{np}{}", 100.0 * c as f64 / nr as f64, hs.join(" "), if c == nr as u64 { if full == 0 { " | ALL DONE, no class reaches all rows" } else { " | ALL DONE, SEE COMPLETE*.txt" } } else { "" }); }
        // col G reps class... : |N(theta)| from every column
        "col" => { let r = read_reps(&a[3]); for s in &a[4..] { let i: usize = s.parse().unwrap(); let b = base(&g, r[i].0); let mut o = vec![]; for x in 1..n { let mut m = 0u64; for v in 0..n { if b.iter().any(|q| q[x] as usize == v) { continue; } search(&g, &b, &[(0, 0), (x, v)], &mut |_| m += 1); } o.push(m); if n == 20 && x >= 4 { break; } } println!("class {i} |N| by column {o:?}"); } }
        // orbit G reps step : number of distinct images against |W|/stab
        "orbit" => { let r = read_reps(&a[3]); let st: usize = a[4].parse().unwrap(); let sy = Sym::new(&g); let mut c = 0; for i in (0..r.len()).step_by(st).chain(r.len().saturating_sub(200)..r.len()) { let im = sy.images(&r[i].0); assert!(im.len() as u64 == sy.order() / r[i].1 as u64); for (k, y) in im.iter().enumerate() { if k % 97 == 0 { assert!(sy.canon(y) == r[i]); } } c += 1; } println!("{} orbit sizes and canonical forms ok on {c} classes", g.name); }
        "speed" => { let r = read_reps(&a[3]); let mut nn = 0; let mut m = 0; for i in 0..40 { let b = base(&g, r[i * (r.len() / 41)].0); let c = cell(&g, &b, 0).unwrap(); nn += search(&g, &b, &[(0, 0), c], &mut |_| m += 1); } println!("{nn} nodes {m} rows {:.2}s", t0.elapsed().as_secs_f64()); }
        _ => panic!("mode") }
}
