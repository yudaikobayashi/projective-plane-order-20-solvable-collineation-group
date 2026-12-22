// Second, independent formulation (Rust): multipartite clique search.
// Coordinates as in model.py (see SUMMARY.md): n + 1 = 3p, tau of order p, kappa of order p-1 with
// kappa tau kappa^-1 = tau^g, t = kappa^((p-1)/2) elation with centre c, psi = kappa^2 of order q = (p-1)/2.
// Rows = lines through c other than L, a; row v passes through beta_v on D_0; row 0 = m (kappa-fixed).
// The other rows form (n-2)/q psi-orbits, orbit i has representative row 1 + q i.
// Candidate for orbit i: a full row r, r[D_0] = 1 + q i, t-invariant, satisfying every condition among
// r, psi r, ..., psi^{q-1} r, m (and optional planted rows). Compatible pair: every condition between two orbits.
// A configuration = one candidate per orbit, pairwise compatible (this is all of conditions (1)-(5) of model.py).
//
// usage: clique search N P G THREADS          m over A1 in {0,1}, D1 in {0,1}, D_{p-1} in 0..n-2; resumable (done_N.txt)
//        clique plant N P G ROWSFILE HIDE      real array planted, last HIDE orbits re-enumerated, count completions
use std::collections::HashSet;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

#[link(name = "kernel32")]
extern "system" { fn GetCurrentProcess() -> isize; fn SetPriorityClass(h: isize, c: u32) -> i32; }

const U: u8 = 255;
const W: usize = 32;
type Row = [u8; W];

#[derive(Clone)]
struct G { p: usize, q: usize, h: usize, nl: usize, nc: usize, pi: Vec<u8>, pairs: Vec<Vec<(usize, usize)>> }
impl G {
    fn new(n: usize, p: usize, g: usize) -> G {
        assert!(n + 1 == 3 * p && n <= W);
        let q = (p - 1) / 2; let nl = n - 1;
        let mut pi = vec![0u8; nl];
        for u in 1..nl { let b = 1 + q * ((u - 1) / q); pi[u] = (b + ((u - 1) % q + 1) % q) as u8; }
        let mut gg = G { p, q, h: g * g % p, nl, nc: n, pi, pairs: vec![] };
        // pairs[k] = (column of r, column of w) compared in "r meets tau^k w"
        gg.pairs = (0..p).map(|k| {
            let mut v = vec![];
            if k > 0 {
                for i in 1..p { let j = (i + p - k) % p; if j != 0 { v.push((gg.a(i), gg.a(j))); } }
                for i in 0..p { let j = (i + p - k) % p; v.push((gg.d(i), gg.d(j))); v.push((gg.e(i), gg.e(j))); }
            }
            v }).collect();
        gg
    }
    fn a(&self, k: usize) -> usize { k - 1 }
    fn d(&self, k: usize) -> usize { self.p - 1 + k }
    fn e(&self, k: usize) -> usize { 2 * self.p - 1 + k }
    #[inline] fn perm(&self, x: u8) -> u8 { if x == U { U } else { self.pi[x as usize] } }
    fn psi(&self, r: &Row) -> Row {
        let p = self.p; let mut o = [U; W];
        for k in 1..p { o[self.a(self.h * k % p)] = self.perm(r[self.a(k)]); }
        for k in 0..p { o[self.d(self.h * k % p)] = self.perm(r[self.d(k)]); o[self.e(self.h * k % p)] = self.perm(r[self.e(k)]); }
        o
    }
    #[inline] fn meet(&self, r: &Row, w: &Row, k: usize) -> (u32, u32) {
        let mut c = 0; let mut unk = 0;
        for &(x, y) in &self.pairs[k] { let (s, t) = (r[x], w[y]); if s == U || t == U { unk += 1 } else if s == t { c += 1 } }
        (c, unk)
    }
    #[inline] fn clash(&self, r: &Row, w: &Row) -> bool { (0..self.nc).any(|c| r[c] != U && r[c] == w[c]) }
    fn tfill(&self, r: &mut Row) {
        let p = self.p;
        for k in 1..p { if r[self.a(k)] != U { r[self.a(p - k)] = r[self.a(k)]; } }
        for k in 0..p { if r[self.d(k)] != U { r[self.e((p - k) % p)] = r[self.d(k)]; } }
    }
    fn orbit(&self, r: &Row) -> Vec<Row> { let mut o = vec![*r]; for _ in 1..self.q { let x = self.psi(o.last().unwrap()); o.push(x); } o }
    // conditions among r's orbit and the fixed rows `fixed` (each given with its whole psi-orbit)
    fn ok_self(&self, r: &Row, fixed: &[Row], complete: bool) -> bool {
        let orb = self.orbit(r);
        for (idx, w) in orb.iter().chain(fixed.iter()).enumerate() {
            if idx > 0 && self.clash(r, w) { return false; }
            for k in 1..self.p {
                let (c, unk) = self.meet(r, w, k);
                if c > 1 || c + unk < 1 || (complete && c != 1) { return false; }
            }
        }
        true
    }
    fn enum_rows(&self, v: usize, fixed: &[Row]) -> Vec<Row> {
        let mut cells: Vec<usize> = (1..self.p).map(|k| self.d(k)).collect();
        for k in 1..=self.q { cells.push(self.a(k)); }
        let mut r = [U; W]; r[self.d(0)] = v as u8; self.tfill(&mut r);
        let mut out = vec![]; self.rec(&cells, 0, r, fixed, &mut out); out
    }
    // DFS with dynamic cell ordering (fewest feasible values first)
    fn rec(&self, cells: &[usize], _i: usize, r: Row, fixed: &[Row], out: &mut Vec<Row>) {
        let mut best: Option<(usize, Vec<Row>)> = None;
        for &c in cells {
            if r[c] != U { continue; }
            let mut opts = vec![];
            for v in 0..self.nl as u8 {
                let mut s = r; s[c] = v; self.tfill(&mut s);
                if self.ok_self(&s, fixed, false) { opts.push(s); }
            }
            if opts.is_empty() { return; }
            if best.as_ref().map_or(true, |b| opts.len() < b.1.len()) { best = Some((c, opts)); }
        }
        match best {
            None => { if self.ok_self(&r, fixed, true) { out.push(r); } }
            Some((_, opts)) => { for s in opts { self.rec(cells, 0, s, fixed, out); } }
        }
    }
    // ---- meet-in-the-middle enumeration: A-columns and D/E-columns are independent except through the counts ----
    fn is_a(&self, c: usize) -> bool { c < self.p - 1 }
    // per-type check: clashes on columns of the type, meet counts over pairs of the type; returns count vector or None
    fn part_counts(&self, r: &Row, fixed: &[Row], ta: bool) -> Option<Vec<u8>> {
        let orb = self.orbit(r); let mut v = vec![];
        for (idx, w) in orb.iter().chain(fixed.iter()).enumerate() {
            if idx > 0 && (0..self.nc).any(|c| self.is_a(c) == ta && r[c] != U && r[c] == w[c]) { return None; }
            for k in 1..self.p {
                let mut cnt = 0u8;
                for &(x, y) in &self.pairs[k] { if self.is_a(x) != ta { continue; }
                    let (s, t) = (r[x], w[y]); if s != U && t != U && s == t { cnt += 1; } }
                if cnt > 1 { return None; }
                v.push(cnt);
            }
        }
        Some(v)
    }
    fn part_rec(&self, cells: &[usize], i: usize, r: Row, fixed: &[Row], ta: bool, out: &mut Vec<(Row, Vec<u8>)>) {
        if i == cells.len() { if let Some(v) = self.part_counts(&r, fixed, ta) { out.push((r, v)); } return; }
        for val in 0..self.nl as u8 {
            let mut s = r; s[cells[i]] = val; self.tfill(&mut s);
            if self.part_counts(&s, fixed, ta).is_some() { self.part_rec(cells, i + 1, s, fixed, ta, out); }
        }
    }
    fn enum_rows_mitm(&self, v: usize, fixed: &[Row]) -> Vec<Row> {
        let mut base = [U; W]; base[self.d(0)] = v as u8; self.tfill(&mut base);
        let acells: Vec<usize> = (1..=self.q).map(|k| self.a(k)).collect();
        let dcells: Vec<usize> = (1..self.p).map(|k| self.d(k)).collect();
        let mut pa = vec![]; self.part_rec(&acells, 0, base, fixed, true, &mut pa);
        let mut map: std::collections::HashMap<Vec<u8>, Vec<Row>> = std::collections::HashMap::new();
        for (r, cv) in pa { map.entry(cv).or_default().push(r); }
        let mut pd = vec![]; self.part_rec(&dcells, 0, base, fixed, false, &mut pd);
        let mut out = vec![];
        for (rd, cv) in pd {
            let need: Vec<u8> = cv.iter().map(|&x| 1 - x).collect();
            if let Some(list) = map.get(&need) { for ra in list {
                let mut r = rd; for c in 0..self.nc { if self.is_a(c) { r[c] = ra[c]; } }
                assert!(self.ok_self(&r, fixed, true)); out.push(r); } }
        }
        out.sort(); out
    }
    fn part_rec_cb(&self, cells: &[usize], i: usize, r: Row, fixed: &[Row], ta: bool, cb: &mut dyn FnMut(Row, Vec<u8>)) {
        if i == cells.len() { if let Some(v) = self.part_counts(&r, fixed, ta) { cb(r, v); } return; }
        for val in 0..self.nl as u8 {
            let mut s = r; s[cells[i]] = val; self.tfill(&mut s);
            if self.part_counts(&s, fixed, ta).is_some() { self.part_rec_cb(cells, i + 1, s, fixed, ta, cb); }
        }
    }
    fn enum_mitm_cb(&self, v: usize, fixed: &[Row], out: &mut dyn FnMut(Row)) {
        let mut base = [U; W]; base[self.d(0)] = v as u8; self.tfill(&mut base);
        let acells: Vec<usize> = (1..=self.q).map(|k| self.a(k)).collect();
        let dcells: Vec<usize> = (1..self.p).map(|k| self.d(k)).collect();
        let mut map: std::collections::HashMap<Vec<u8>, Vec<Row>> = std::collections::HashMap::new();
        self.part_rec_cb(&acells, 0, base, fixed, true, &mut |r, cv| map.entry(cv).or_default().push(r));
        self.part_rec_cb(&dcells, 0, base, fixed, false, &mut |rd, cv| {
            let need: Vec<u8> = cv.iter().map(|&x| 1 - x).collect();
            if let Some(list) = map.get(&need) { for ra in list {
                let mut r = rd; for c in 0..self.nc { if self.is_a(c) { r[c] = ra[c]; } }
                debug_assert!(self.ok_self(&r, fixed, true)); out(r); } }
        });
    }
    // canonical form under relabellings commuting with pi (a-labels) / sigma (D-labels) that fix every cycle in fa / fd pointwise
    fn canon(&self, r: &Row, fa: &[bool], fd: &[bool]) -> Row {
        let nl = self.nl; let q = self.q;
        let cyc = |u: usize| if u == 0 { usize::MAX } else { (u - 1) / q };
        let mut out = *r;
        for (cols_a, fixed) in [(true, fa), (false, fd)] {
            let mut map = vec![U; nl];
            for u in 0..nl { if fixed[u] { map[u] = u as u8; } }
            // free target cycles in increasing order
            let mut targets: Vec<usize> = (0..(nl - 1) / q).filter(|&c| !fixed[1 + q * c]).collect(); targets.reverse();
            for c in 0..self.nc {
                if self.is_a(c) != cols_a { continue; }
                let u = r[c] as usize;
                if map[u] == U {
                    let cu = cyc(u); assert!(cu != usize::MAX);
                    let tcyc = targets.pop().unwrap(); let j = (u - 1) % q;
                    for i in 0..q { map[1 + q * cu + (j + i) % q] = (1 + q * tcyc + i) as u8; }
                }
                out[c] = map[u];
            }
        }
        out
    }
    // fail-first DFS (independent of the meet-in-the-middle split), streaming
    fn rec_cb(&self, cells: &[usize], r: Row, fixed: &[Row], out: &mut dyn FnMut(Row)) {
        let mut best: Option<Vec<Row>> = None;
        for &c in cells {
            if r[c] != U { continue; }
            let mut opts = vec![];
            for v in 0..self.nl as u8 { let mut s = r; s[c] = v; self.tfill(&mut s); if self.ok_self(&s, fixed, false) { opts.push(s); } }
            if opts.is_empty() { return; }
            if best.as_ref().map_or(true, |b| opts.len() < b.len()) { best = Some(opts); }
        }
        match best { None => { if self.ok_self(&r, fixed, true) { out(r); } }, Some(opts) => { for s in opts { self.rec_cb(cells, s, fixed, out); } } }
    }
    fn compat(&self, r: &Row, sorb: &[Row]) -> bool {
        for s in sorb { if self.clash(r, s) { return false; } for k in 1..self.p { if self.meet(r, s, k).0 != 1 { return false; } } }
        true
    }
    fn m_row(&self, x: u8, y: u8, z: u8) -> Option<Row> {
        let mut m = [U; W]; m[self.a(1)] = x; m[self.d(0)] = 0; m[self.d(1)] = y; m[self.d(self.p - 1)] = z;
        for _ in 0..4 * self.p { self.tfill(&mut m); let ps = self.psi(&m); for c in 0..self.nc { if m[c] == U && ps[c] != U { m[c] = ps[c]; } } }
        if (0..self.nc).any(|c| m[c] == U) || self.psi(&m) != m { return None; }
        if (1..self.p).all(|k| self.meet(&m, &m, k).0 == 1) { Some(m) } else { None }
    }
}

struct Part { cands: Vec<Row>, orbs: Vec<Vec<Row>> }
fn make_part(g: &G, cands: Vec<Row>) -> Part { let orbs = cands.iter().map(|r| g.orbit(r)).collect(); Part { cands, orbs } }

fn search(g: &G, parts: &[Part], depth: usize, mut lists: Vec<Vec<usize>>, order: &[usize], states: &mut [u64], sols: &mut Vec<Vec<(usize, usize)>>, chosen: &mut Vec<(usize, usize)>) {
    if depth == order.len() { sols.push(chosen.clone()); return; }
    let bi = (depth..order.len()).min_by_key(|&t| lists[t].len()).unwrap();
    let mut order2 = order.to_vec(); order2.swap(depth, bi); lists.swap(depth, bi);
    let pd = order2[depth];
    for &ci in &lists[depth] {
        states[depth] += 1;
        let r = &parts[pd].cands[ci];
        let mut nl = lists.clone(); let mut dead = false;
        for t in depth + 1..order2.len() {
            nl[t] = lists[t].iter().cloned().filter(|&cj| g.compat(r, &parts[order2[t]].orbs[cj])).collect();
            if nl[t].is_empty() { dead = true; break; }
        }
        if dead { continue; }
        chosen.push((pd, ci)); search(g, parts, depth + 1, nl, &order2, states, sols, chosen); chosen.pop();
    }
}

fn read_rows(fname: &str) -> Vec<Row> {
    BufReader::new(File::open(fname).unwrap()).lines().map(|l| { let mut r = [U; W];
        for (i, s) in l.unwrap().split_whitespace().enumerate() { r[i] = s.parse().unwrap(); } r }).collect()
}
fn fmt(g: &G, r: &Row) -> String { (0..g.nc).map(|c| r[c].to_string()).collect::<Vec<_>>().join(" ") }

fn main() {
    unsafe { SetPriorityClass(GetCurrentProcess(), 0x40); }
    let a: Vec<String> = std::env::args().collect();
    let (n, p, gg): (usize, usize, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap(), a[4].parse().unwrap());
    let g = G::new(n, p, gg);
    let norb = (g.nl - 1) / g.q;
    if a[1] == "plant" {
        let rows = read_rows(&a[5]); let hide: usize = a[6].parse().unwrap();
        let m = rows[0];
        println!("m: psi-fixed {}, m meets tau^k m once {}", g.psi(&m) == m, (1..p).all(|k| g.meet(&m, &m, k).0 == 1));
        let mut fixed = vec![m];
        for i in 0..norb - hide { fixed.extend(g.orbit(&rows[1 + g.q * i])); }
        let mut parts = vec![]; let mut realidx = vec![];
        for i in 0..norb {
            let real = rows[1 + g.q * i];
            let cands = if i + hide < norb { vec![real] } else if std::env::var("OLDENUM").is_ok() { g.enum_rows(1 + g.q * i, &fixed) } else { g.enum_rows_mitm(1 + g.q * i, &fixed) };
            let ri = cands.iter().position(|c| *c == real);
            println!("orbit {}: {} candidates, real row among them: {:?}", i, cands.len(), ri);
            realidx.push(ri.unwrap_or(usize::MAX)); parts.push(make_part(&g, cands));
        }
        let order: Vec<usize> = (0..norb).collect();
        let lists: Vec<Vec<usize>> = parts.iter().map(|p| (0..p.cands.len()).collect()).collect();
        let mut st = vec![0u64; norb]; let mut sols = vec![];
        search(&g, &parts, 0, lists, &order, &mut st, &mut sols, &mut vec![]);
        let real = sols.iter().any(|s| s.iter().all(|&(pd, ci)| realidx[pd] == ci));
        println!("hide {}: completions {}, real configuration among them: {}", hide, sols.len(), real);
        return;
    }
    if a[1] == "count1" {   // both enumerators on the sub-case row1[D_1] = v (v in env V), m = env M
        let ms: Vec<u8> = std::env::var("M").unwrap().split(',').map(|s| s.parse().unwrap()).collect();
        let m = g.m_row(ms[0], ms[1], ms[2]).unwrap();
        let mut hist = vec![0u64; g.nl]; let t0 = std::time::Instant::now();
        g.enum_mitm_cb(1, &[m], &mut |r| hist[r[g.d(1)] as usize] += 1);
        println!("mitm: total {}, by row1[D_1]: {:?} ({:.0}s)", hist.iter().sum::<u64>(), hist, t0.elapsed().as_secs_f64());
        let mut cells: Vec<usize> = (2..g.p).map(|k| g.d(k)).collect(); for k in 1..=g.q { cells.push(g.a(k)); }
        for v in std::env::var("V").unwrap().split(',').map(|s| s.parse::<u8>().unwrap()) {
            let mut base = [U; W]; base[g.d(0)] = 1; base[g.d(1)] = v; g.tfill(&mut base);
            let mut cnt = 0u64; let t0 = std::time::Instant::now();
            if g.ok_self(&base, &[m], false) { g.rec_cb(&cells, base, &[m], &mut |_r| cnt += 1); }
            println!("fail-first: row1[D_1] = {}: {} (mitm {}) ({:.0}s)", v, cnt, hist[v as usize], t0.elapsed().as_secs_f64());
            std::io::stdout().flush().unwrap();
        }
        return;
    }
    if a[1] == "count0" {   // count orbit-0 candidates for m = env M with the fail-first DFS, and their representatives
        let ms: Vec<u8> = std::env::var("M").unwrap().split(',').map(|s| s.parse().unwrap()).collect();
        let m = g.m_row(ms[0], ms[1], ms[2]).unwrap();
        let mut cells: Vec<usize> = (1..g.p).map(|k| g.d(k)).collect(); for k in 1..=g.q { cells.push(g.a(k)); }
        let mut base = [U; W]; base[g.d(0)] = 1; g.tfill(&mut base);
        let cyc_of = |u: usize| if u == 0 { vec![0usize] } else { let b = 1 + g.q * ((u - 1) / g.q); (b..b + g.q).collect() };
        let mut fa = vec![false; g.nl]; let mut fd = vec![false; g.nl]; fa[0] = true; fd[0] = true;
        for c in 0..g.nc { let set = if g.is_a(c) { &mut fa } else { &mut fd }; for u in cyc_of(m[c] as usize) { set[u] = true; } }
        for u in cyc_of(1) { fd[u] = true; }
        let mut hm: HashSet<Row> = HashSet::new(); let mut total = 0u64;
        g.rec_cb(&cells, base, &[m], &mut |r| { total += 1; hm.insert(g.canon(&r, &fa, &fd)); });
        println!("count0 (fail-first DFS): {} candidates, {} representatives", total, hm.len());
        let mut v: Vec<Row> = hm.into_iter().collect(); v.sort();
        let mut f = File::create(format!("reps_failfirst_{}.txt", n)).unwrap(); for r in &v { writeln!(f, "{}", fmt(&g, r)).unwrap(); }
        return;
    }
    if a[1] == "search2" { search2(&g, a[5].parse().unwrap()); return; }
    let threads: usize = a[5].parse().unwrap();
    let dname = format!("done_{}.txt", n);
    let done: HashSet<(usize, usize)> = match File::open(&dname) {
        Ok(f) => BufReader::new(f).lines().filter_map(|l| { let l = l.ok()?; let v: Vec<usize> = l.split_whitespace().take(2).filter_map(|s| s.parse().ok()).collect(); if v.len() == 2 { Some((v[0], v[1])) } else { None } }).collect(),
        Err(_) => HashSet::new() };
    let log = Arc::new(Mutex::new(OpenOptions::new().create(true).append(true).open(&dname).unwrap()));
    let mut mcases = vec![];
    for x in 0..2u8 { for y in 0..2u8 { for z in 0..g.nl as u8 { if let Some(m) = g.m_row(x, y, z) { mcases.push(((x, y, z), m)); } } } }
    println!("n = {}: m cases passing m-vs-m: {} of {}", n, mcases.len(), 4 * g.nl);
    let mut grand = (vec![0u64; norb + 1], 0usize);
    for (mi, ((x, y, z), m)) in mcases.iter().enumerate() {
        let t0 = std::time::Instant::now();
        if let Ok(only) = std::env::var("MCASES") { if !only.split(',').any(|s| s.parse::<usize>().ok() == Some(mi)) { continue; } }
        // candidates: cached in cand_N_mi_i.txt; enumerated in parallel over orbits
        let mut cand: Vec<Vec<Row>> = vec![vec![]; norb];
        for chunk in (0..norb).collect::<Vec<_>>().chunks(threads) {
            let ths: Vec<_> = chunk.iter().map(|&i| { let (g, m) = (g.clone(), *m); (i, std::thread::spawn(move || {
                let fname = format!("cand_{}_{}_{}.txt", g.nc, mi, i);
                if let Ok(f) = File::open(&fname) { let v: Vec<Row> = BufReader::new(f).lines().map(|l| { let mut r = [U; W];
                    for (j, s) in l.unwrap().split_whitespace().enumerate() { r[j] = s.parse().unwrap(); } r }).collect(); return v; }
                let v = if std::env::var("OLDENUM").is_ok() { g.enum_rows(1 + g.q * i, &[m]) } else { g.enum_rows_mitm(1 + g.q * i, &[m]) };
                let tmp = format!("{}.tmp", fname);
                { let mut f = File::create(&tmp).unwrap(); for r in &v { writeln!(f, "{}", fmt(&g, r)).unwrap(); } }
                std::fs::rename(&tmp, &fname).unwrap();
                v })) }).collect();
            for (i, h) in ths { cand[i] = h.join().unwrap(); }
        }
        let parts: Vec<Part> = cand.into_iter().map(|v| make_part(&g, v)).collect();
        let sizes: Vec<usize> = parts.iter().map(|p| p.cands.len()).collect();
        println!("m case {} (A1={}, D1={}, D{}={}): m = [{}], candidates per orbit {:?} ({:.1}s)", mi, x, y, p - 1, z, fmt(&g, m), sizes, t0.elapsed().as_secs_f64());
        std::io::stdout().flush().unwrap();
        if sizes.iter().any(|&s| s == 0) { writeln!(log.lock().unwrap(), "{} {} empty-orbit", mi, usize::MAX).unwrap(); continue; }
        let p0 = (0..norb).min_by_key(|&i| sizes[i]).unwrap();
        let rest: Vec<usize> = (0..norb).filter(|&i| i != p0).collect();
        let tasks: Vec<usize> = (0..sizes[p0]).filter(|t| !done.contains(&(mi, *t))).collect();
        let (parts, tasks, next) = (Arc::new(parts), Arc::new(tasks), Arc::new(AtomicUsize::new(0)));
        let total = Arc::new(Mutex::new((vec![0u64; norb + 1], 0usize)));
        let hs: Vec<_> = (0..threads).map(|_| {
            let (g, parts, tasks, next, log, total, rest) = (g.clone(), parts.clone(), tasks.clone(), next.clone(), log.clone(), total.clone(), rest.clone());
            std::thread::spawn(move || loop {
                let t = next.fetch_add(1, Ordering::SeqCst); if t >= tasks.len() { break; }
                let ci = tasks[t]; let r = parts[p0].cands[ci];
                let lists: Vec<Vec<usize>> = rest.iter().map(|&pj| (0..parts[pj].cands.len()).filter(|&cj| g.compat(&r, &parts[pj].orbs[cj])).collect()).collect();
                let mut states = vec![0u64; norb + 1]; states[0] = 1; let mut sols = vec![];
                if lists.iter().all(|l| !l.is_empty()) {
                    let mut st = vec![0u64; norb - 1];
                    search(&g, &parts, 0, lists, &rest, &mut st, &mut sols, &mut vec![(p0, ci)]);
                    for d in 0..norb - 1 { states[d + 1] = st[d]; }
                }
                let s: Vec<String> = states.iter().map(|x| x.to_string()).collect();
                writeln!(log.lock().unwrap(), "{} {} states {} sols {}", mi, ci, s.join(","), sols.len()).unwrap();
                if !sols.is_empty() { let mut f = OpenOptions::new().create(true).append(true).open(format!("sols_{}.txt", g.nc)).unwrap();
                    for so in &sols { let rows: Vec<String> = so.iter().map(|&(pd, c)| format!("o{}: {}", pd, fmt(&g, &parts[pd].cands[c]))).collect();
                        writeln!(f, "mcase {} | {}", mi, rows.join(" | ")).unwrap(); } }
                let mut tt = total.lock().unwrap(); for d in 0..norb { tt.0[d] += states[d]; } tt.1 += sols.len();
            }) }).collect();
        for h in hs { h.join().unwrap(); }
        let tt = total.lock().unwrap();
        println!("  m case {} done: states per depth {:?}, configurations {} ({:.1}s)", mi, &tt.0[..norb], tt.1, t0.elapsed().as_secs_f64());
        for d in 0..norb { grand.0[d] += tt.0[d]; } grand.1 += tt.1;
        std::io::stdout().flush().unwrap();
    }
    println!("TOTAL (this run): states per depth {:?}, configurations {}", &grand.0[..norb], grand.1);
}

// search2: one m (env M = "x,y,z"), first orbit (rep row 1) reduced modulo the label symmetries fixing m and row 1,
// then for each representative R: enumerate the other orbits against m + orbit(R) and run the clique search.
fn search2(g: &G, threads: usize) {
    let n = g.nc; let norb = (g.nl - 1) / g.q;
    let ms: Vec<u8> = std::env::var("M").unwrap().split(',').map(|s| s.parse().unwrap()).collect();
    let m = g.m_row(ms[0], ms[1], ms[2]).expect("m fails m-vs-m");
    println!("n = {}, m = [{}]", n, fmt(g, &m));
    let cyc_of = |u: usize| if u == 0 { vec![0usize] } else { let b = 1 + g.q * ((u - 1) / g.q); (b..b + g.q).collect() };
    let mut fa = vec![false; g.nl]; let mut fd = vec![false; g.nl];
    fa[0] = true; fd[0] = true;
    for c in 0..g.nc { let set = if g.is_a(c) { &mut fa } else { &mut fd }; for u in cyc_of(m[c] as usize) { set[u] = true; } }
    for u in cyc_of(1) { fd[u] = true; }   // row 1 (first orbit) is kept
    println!("fixed a-labels {:?}", (0..g.nl).filter(|&u| fa[u]).collect::<Vec<_>>());
    println!("fixed D-labels {:?}", (0..g.nl).filter(|&u| fd[u]).collect::<Vec<_>>());
    let rname = format!("reps_{}.txt", n);
    let reps: Vec<(Row, u64)> = if let Ok(f) = File::open(&rname) {
        BufReader::new(f).lines().map(|l| { let l = l.unwrap(); let mut it = l.split_whitespace(); let mult: u64 = it.next().unwrap().parse().unwrap();
            let mut r = [U; W]; for (j, s) in it.enumerate() { r[j] = s.parse().unwrap(); } (r, mult) }).collect()
    } else {
        let t0 = std::time::Instant::now();
        let mut hm: std::collections::HashMap<Row, u64> = std::collections::HashMap::new(); let mut total = 0u64;
        g.enum_mitm_cb(1, &[m], &mut |r| { total += 1; *hm.entry(g.canon(&r, &fa, &fd)).or_insert(0) += 1; });
        let mut v: Vec<(Row, u64)> = hm.into_iter().collect(); v.sort();
        let tmp = format!("{}.tmp", rname);
        { let mut f = File::create(&tmp).unwrap(); for (r, k) in &v { writeln!(f, "{} {}", k, fmt(g, r)).unwrap(); } }
        std::fs::rename(&tmp, &rname).unwrap();
        println!("orbit 0: {} candidates, {} representatives ({:.0}s)", total, v.len(), t0.elapsed().as_secs_f64());
        v
    };
    println!("representatives of the first orbit: {}, total multiplicity {}", reps.len(), reps.iter().map(|x| x.1).sum::<u64>());
    std::io::stdout().flush().unwrap();
    let dname = format!("done2_{}.txt", n);
    let done: HashSet<usize> = match File::open(&dname) { Ok(f) => BufReader::new(f).lines().filter_map(|l| l.ok()?.split_whitespace().next()?.parse().ok()).collect(), Err(_) => HashSet::new() };
    let log = Arc::new(Mutex::new(OpenOptions::new().create(true).append(true).open(&dname).unwrap()));
    let todo: Arc<Vec<usize>> = Arc::new((0..reps.len()).filter(|i| !done.contains(i)).collect());
    let reps = Arc::new(reps); let next = Arc::new(AtomicUsize::new(0));
    let hs: Vec<_> = (0..threads).map(|_| { let (g, reps, todo, next, log) = (g.clone(), reps.clone(), todo.clone(), next.clone(), log.clone());
        std::thread::spawn(move || loop {
            let t = next.fetch_add(1, Ordering::SeqCst); if t >= todo.len() { break; }
            let ri = todo[t]; let (rep, mult) = reps[ri];
            let mut fixed = vec![m]; fixed.extend(g.orbit(&rep));
            let parts: Vec<Part> = (1..norb).map(|i| { let mut v = vec![]; g.enum_mitm_cb(1 + g.q * i, &fixed, &mut |r| v.push(r)); make_part(&g, v) }).collect();
            let sizes: Vec<usize> = parts.iter().map(|p| p.cands.len()).collect();
            let mut st = vec![0u64; norb - 1]; let mut sols = vec![];
            if sizes.iter().all(|&s| s > 0) {
                let order: Vec<usize> = (0..norb - 1).collect();
                let lists: Vec<Vec<usize>> = parts.iter().map(|p| (0..p.cands.len()).collect()).collect();
                search(&g, &parts, 0, lists, &order, &mut st, &mut sols, &mut vec![]);
            }
            writeln!(log.lock().unwrap(), "{} mult {} sizes {:?} states {:?} sols {}", ri, mult, sizes, st, sols.len()).unwrap();
            if !sols.is_empty() { let mut f = OpenOptions::new().create(true).append(true).open(format!("sols2_{}.txt", g.nc)).unwrap();
                for so in &sols { let rows: Vec<String> = so.iter().map(|&(pd, c)| fmt(&g, &parts[pd].cands[c])).collect();
                    writeln!(f, "rep {} [{}] | {}", ri, fmt(&g, &rep), rows.join(" | ")).unwrap(); } }
        }) }).collect();
    for h in hs { h.join().unwrap(); }
    // summary over the done file
    let f = BufReader::new(File::open(&dname).unwrap());
    let (mut nd, mut ns, mut wsum) = (0usize, 0usize, 0u64);
    for l in f.lines() { let l = l.unwrap(); let w: Vec<&str> = l.split_whitespace().collect();
        let mult: u64 = w[2].parse().unwrap(); let s: usize = w[w.len() - 1].parse().unwrap(); nd += 1; ns += s; wsum += mult * s as u64; }
    println!("done {} / {} representatives; configurations (representatives) {}; weighted by multiplicity {}", nd, reps.len(), ns, wsum);
}
