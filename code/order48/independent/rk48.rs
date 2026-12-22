// rk48.rs — independent re-computation of "Theorem 48" (A4 model), Rust, no crates.
// Model (derived in LOG.md §1): K = A4, P = <rho>, levels = lv, long slots g in K (values 0..lv-1),
// ns short orbits, slots = left cosets gP, values = element k in the coset (0..11) or fixed label 12+t (t < f).
// E_u(a,b) = #{R : a(R) == u . b(u^-1 R)}; array condition E_u(i,i') = 4 (u != 1), E_1(i,i') = 0 (i != i').
use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

const NK: usize = 12;

#[derive(Clone)]
struct Grp {
    perms: Vec<[u8; 4]>,
    mul: [[u8; NK]; NK],
    inv: [u8; NK],
    cos: [u8; NK],
    rep: [u8; 4],
    plist: [u8; 3],
    auts: Vec<[u8; NK]>,
    xphi: Vec<u8>,
}

fn compose(a: &[u8; 4], b: &[u8; 4]) -> [u8; 4] {
    let mut r = [0u8; 4];
    for x in 0..4 { r[x] = a[b[x] as usize]; }
    r
}
fn parity(p: &[u8; 4]) -> usize {
    let mut c = 0;
    for i in 0..4 { for j in i + 1..4 { if p[i] > p[j] { c += 1; } } }
    c % 2
}
fn all_perms4() -> Vec<[u8; 4]> {
    let mut v = vec![];
    for a in 0..4u8 { for b in 0..4u8 { for c in 0..4u8 { for d in 0..4u8 {
        let p = [a, b, c, d];
        let mut s = HashSet::new();
        for x in p.iter() { s.insert(*x); }
        if s.len() == 4 { v.push(p); }
    }}}}
    v
}

impl Grp {
    fn new() -> Grp {
        let s4 = all_perms4();
        let perms: Vec<[u8; 4]> = s4.iter().filter(|p| parity(p) == 0).cloned().collect();
        assert_eq!(perms.len(), 12);
        assert_eq!(perms[0], [0, 1, 2, 3]);
        let idx = |p: &[u8; 4]| perms.iter().position(|q| q == p).unwrap() as u8;
        let mut mul = [[0u8; NK]; NK];
        let mut inv = [0u8; NK];
        for a in 0..NK { for b in 0..NK { mul[a][b] = idx(&compose(&perms[a], &perms[b])); } }
        for a in 0..NK { for b in 0..NK { if mul[a][b] == 0 { inv[a] = b as u8; } } }
        let rho = idx(&[1, 2, 0, 3]);
        let rho2 = mul[rho as usize][rho as usize];
        let plist = [0u8, rho, rho2];
        let mut cos = [255u8; NK];
        let mut rep = [0u8; 4];
        let mut nc = 0;
        for g in 0..NK {
            if cos[g] == 255 {
                rep[nc] = g as u8;
                for p in plist.iter() { cos[mul[g][*p as usize] as usize] = nc as u8; }
                nc += 1;
            }
        }
        assert_eq!(nc, 4);
        let mut auts = vec![];
        let mut xphi = vec![];
        for s in s4.iter() {
            let mut sinv = [0u8; 4];
            for x in 0..4 { sinv[s[x] as usize] = x as u8; }
            let mut phi = [0u8; NK];
            for k in 0..NK { phi[k] = idx(&compose(&compose(s, &perms[k]), &sinv)); }
            // x with phi(P) = x P x^-1
            let ph: HashSet<u8> = plist.iter().map(|p| phi[*p as usize]).collect();
            let mut xf = 255u8;
            for x in 0..NK {
                let c: HashSet<u8> = plist.iter().map(|p| mul[mul[x][*p as usize] as usize][inv[x] as usize]).collect();
                if c == ph { xf = x as u8; break; }
            }
            assert!(xf != 255);
            auts.push(phi);
            xphi.push(xf);
        }
        Grp { perms, mul, inv, cos, rep, plist, auts, xphi }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
struct Row { l: [u8; 12], s: [[u8; 4]; 2] }

#[derive(Clone, Copy)]
struct Par { lv: usize, ns: usize, f: usize }

fn par_of(n: usize) -> Par {
    match n { 20 => Par { lv: 5, ns: 2, f: 2 }, 16 => Par { lv: 4, ns: 1, f: 1 }, _ => panic!("n") }
}

// E_u(a, b)
fn e_u(g: &Grp, p: &Par, u: usize, a: &Row, b: &Row) -> usize {
    let ui = g.inv[u] as usize;
    let mut c = 0;
    for x in 0..NK { if a.l[x] == b.l[g.mul[ui][x] as usize] { c += 1; } }
    for o in 0..p.ns {
        for cc in 0..4 {
            let c2 = g.cos[g.mul[ui][g.rep[cc] as usize] as usize] as usize;
            let va = a.s[o][cc];
            let vb = b.s[o][c2];
            if va < 12 { if vb < 12 && g.mul[u][vb as usize] == va { c += 1; } } else if va == vb { c += 1; }
        }
    }
    c
}

fn row_ok(g: &Grp, p: &Par, a: &Row) -> bool {
    // structural: long values < lv, short values in their coset or fixed
    for x in 0..NK { if a.l[x] as usize >= p.lv { return false; } }
    for o in 0..p.ns { for c in 0..4 {
        let v = a.s[o][c];
        if v < 12 { if g.cos[v as usize] as usize != c { return false; } } else if (v - 12) as usize >= p.f { return false; }
    }}
    (1..NK).all(|u| e_u(g, p, u, a, a) == 4)
}
fn pair_ok(g: &Grp, p: &Par, a: &Row, b: &Row) -> bool {
    e_u(g, p, 0, a, b) == 0 && (1..NK).all(|u| e_u(g, p, u, a, b) == 4)
}

#[derive(Clone, Copy, Debug)]
struct Tr { phi: usize, h: u8, pi: [u8; 5], e: [u8; 2], s: [[u8; 2]; 2], swap: bool }

fn apply(g: &Grp, p: &Par, t: &Tr, r: &Row) -> Row {
    let mut n = Row { l: [0; 12], s: [[0; 4]; 2] };
    let phi = &g.auts[t.phi];
    for x in 0..NK { n.l[g.mul[phi[x] as usize][t.h as usize] as usize] = t.pi[r.l[x] as usize]; }
    let xf = g.xphi[t.phi] as usize;
    for o in 0..p.ns {
        let o2 = if t.swap { 1 - o } else { o };
        let y = g.mul[xf][g.plist[t.e[o] as usize] as usize] as usize;
        for c in 0..4 {
            let c2 = g.cos[g.mul[phi[g.rep[c] as usize] as usize][xf] as usize] as usize;
            let v = r.s[o][c];
            let nv = if v < 12 { g.mul[phi[v as usize] as usize][y] } else { 12 + t.s[o][(v - 12) as usize] };
            n.s[o2][c2] = nv;
        }
    }
    n
}

fn perms_n(k: usize) -> Vec<Vec<u8>> {
    if k == 0 { return vec![vec![]]; }
    let mut out = vec![];
    for q in perms_n(k - 1) {
        for pos in 0..k { let mut v = q.clone(); v.insert(pos, (k - 1) as u8); out.push(v); }
    }
    out
}

fn all_tr(p: &Par) -> Vec<Tr> {
    let mut v = vec![];
    let pis = perms_n(p.lv);
    let ss = perms_n(p.f);
    let es: Vec<[u8; 2]> = if p.ns == 2 { (0..9).map(|i| [(i % 3) as u8, (i / 3) as u8]).collect() } else { (0..3).map(|i| [i as u8, 0]).collect() };
    let sps: Vec<[[u8; 2]; 2]> = {
        let mut w = vec![];
        let n2 = if p.ns == 2 { ss.len() } else { 1 };
        for a in 0..ss.len() { for b in 0..n2 {
            let mut m = [[0u8, 1u8]; 2];
            for i in 0..p.f { m[0][i] = ss[a][i]; if p.ns == 2 { m[1][i] = ss[b][i]; } }
            w.push(m);
        }}
        w
    };
    let sw: Vec<bool> = if p.ns == 2 { vec![false, true] } else { vec![false] };
    for phi in 0..24 { for h in 0..12u8 { for pi in pis.iter() { for e in es.iter() { for s in sps.iter() { for w in sw.iter() {
        let mut pa = [0u8, 1, 2, 3, 4];
        for i in 0..p.lv { pa[i] = pi[i]; }
        v.push(Tr { phi, h, pi: pa, e: *e, s: *s, swap: *w });
    }}}}}}
    v
}

fn row_str(p: &Par, r: &Row) -> String {
    let mut s = String::new();
    for x in 0..NK { s.push_str(&format!("{} ", r.l[x])); }
    for o in 0..p.ns { for c in 0..4 { s.push_str(&format!("{} ", r.s[o][c])); } }
    s.trim_end().to_string()
}
fn row_parse(p: &Par, line: &str) -> Row {
    let v: Vec<u8> = line.split_whitespace().map(|x| x.parse().unwrap()).collect();
    let mut r = Row { l: [0; 12], s: [[0; 4]; 2] };
    for x in 0..NK { r.l[x] = v[x]; }
    for o in 0..p.ns { for c in 0..4 { r.s[o][c] = v[12 + 4 * o + c]; } }
    r
}

// ---------- short options ----------
fn short_vals(g: &Grp, p: &Par, c: usize) -> Vec<u8> {
    let mut v: Vec<u8> = (0..12u8).filter(|k| g.cos[*k as usize] as usize == c).collect();
    for t in 0..p.f { v.push(12 + t as u8); }
    v
}
fn short_opts(g: &Grp, p: &Par) -> Vec<[u8; 4]> {
    let vs: Vec<Vec<u8>> = (0..4).map(|c| short_vals(g, p, c)).collect();
    let mut out = vec![];
    for a in vs[0].iter() { for b in vs[1].iter() { for c in vs[2].iter() { for d in vs[3].iter() {
        out.push([*a, *b, *c, *d]);
    }}}}
    out
}
// E_u restricted to one short orbit
fn e_short(g: &Grp, u: usize, a: &[u8; 4], b: &[u8; 4]) -> usize {
    let ui = g.inv[u] as usize;
    let mut c = 0;
    for cc in 0..4 {
        let c2 = g.cos[g.mul[ui][g.rep[cc] as usize] as usize] as usize;
        let va = a[cc]; let vb = b[c2];
        if va < 12 { if vb < 12 && g.mul[u][vb as usize] == va { c += 1; } } else if va == vb { c += 1; }
    }
    c
}

// ---------- step 1: row representatives ----------
fn rg_norm(lv: usize, a: &[u8; 12]) -> [u8; 12] {
    let mut map = [255u8; 8];
    let mut nx = 0u8;
    let mut r = [0u8; 12];
    for x in 0..12 {
        let v = a[x] as usize;
        if map[v] == 255 { map[v] = nx; nx += 1; }
        r[x] = map[v];
    }
    let _ = lv;
    r
}

fn reps(n: usize, dir: &str) {
    let g = Grp::new();
    let p = par_of(n);
    // slot maps
    let mut mu: Vec<([u8; 12], usize)> = vec![];
    for phi in 0..24 { for h in 0..12 {
        let mut m = [0u8; 12];
        for x in 0..12 { m[x] = g.mul[g.auts[phi][x] as usize][h]; }
        mu.push((m, phi));
    }}
    let opts = short_opts(&g, &p);
    let dvec = |o: &[u8; 4]| -> [u8; 12] { let mut d = [0u8; 12]; for u in 1..12 { d[u] = e_short(&g, u, o, o) as u8; } d };
    let od: Vec<[u8; 12]> = opts.iter().map(|o| dvec(o)).collect();
    // index options by diag vector
    let mut by_d: HashMap<[u8; 12], Vec<usize>> = HashMap::new();
    for (i, d) in od.iter().enumerate() { by_d.entry(*d).or_default().push(i); }
    // short-only transformations combined with phi: build all Tr with h=0, pi=id
    let base = all_tr(&p);
    let gl_size: u64 = 288 * (1..=p.lv as u64).product::<u64>();
    // enumerate RG strings
    let mut total_rows: u128 = 0;
    let mut n_lcanon = 0u64;
    let mut reps_out: Vec<(Row, usize)> = vec![];
    let mut nrg = 0u64;
    let mut stack: Vec<([u8; 12], usize, u8)> = vec![([0u8; 12], 0, 0)];
    let mut cnt_check: u128 = 0;
    let mut tot_comps: u128 = 0;
    while let Some((a, pos, mx)) = stack.pop() {
        if pos == 12 {
            nrg += 1;
            let mut dl = [0u8; 12];
            let mut bad = false;
            for u in 1..12 {
                let ui = g.inv[u] as usize;
                let mut c = 0;
                for x in 0..12 { if a[x] == a[g.mul[ui][x] as usize] { c += 1; } }
                if c > 4 { bad = true; break; }
                dl[u] = c;
            }
            if bad { continue; }
            // canonical check
            let mut stab_phis: Vec<usize> = vec![];
            let mut canon = true;
            for (m, phi) in mu.iter() {
                let mut b = [0u8; 12];
                for x in 0..12 { b[m[x] as usize] = a[x]; }
                let b = rg_norm(p.lv, &b);
                if b < a { canon = false; break; }
                if b == a { stab_phis.push(*phi); }
            }
            if !canon { continue; }
            let nvals = (*a.iter().max().unwrap() + 1) as usize;
            // stabiliser size in (phi,h,pi): each matching slot map gives (lv - nvals)! value perms
            let free: u64 = (1..=(p.lv - nvals) as u64).product();
            let stab = stab_phis.len() as u64 * free;
            // target
            let mut tg = [0u8; 12];
            for u in 1..12 { tg[u] = 4 - dl[u]; }
            let mut comps: Vec<Row> = vec![];
            if p.ns == 1 {
                if let Some(l) = by_d.get(&tg) { for i in l { comps.push(Row { l: a, s: [opts[*i], [0; 4]] }); } }
            } else {
                for (i, d) in od.iter().enumerate() {
                    let mut need = [0u8; 12];
                    let mut okk = true;
                    for u in 1..12 { if d[u] > tg[u] { okk = false; break; } need[u] = tg[u] - d[u]; }
                    if !okk { continue; }
                    if let Some(l) = by_d.get(&need) { for j in l { comps.push(Row { l: a, s: [opts[i], opts[*j]] }); } }
                }
            }
            if comps.is_empty() { continue; }
            n_lcanon += 1;
            tot_comps += comps.len() as u128;
            total_rows += (gl_size / stab) as u128 * comps.len() as u128;
            // short group: Tr in base with phi in stab_phis, h=0, pi=id (pi/h act only on long)
            let phiset: HashSet<usize> = stab_phis.iter().cloned().collect();
            let sg: Vec<Tr> = base.iter().filter(|t| t.h == 0 && t.pi[..p.lv].iter().enumerate().all(|(i, v)| *v as usize == i) && phiset.contains(&t.phi)).cloned().collect();
            let compset: HashSet<Row> = comps.iter().cloned().collect();
            for r in comps.iter() {
                let mut minimal = true;
                let mut st = 0usize;
                for t in sg.iter() {
                    let mut q = apply(&g, &p, t, r);
                    q.l = r.l; // long part: phi in stab maps L to itself up to h,pi; we compare short parts only
                    assert!(compset.contains(&q), "short group does not preserve completions");
                    if q.s < r.s { minimal = false; break; }
                    if q.s == r.s { st += 1; }
                }
                if minimal {
                    cnt_check += (sg.len() / st) as u128;
                    reps_out.push((*r, st));
                }
            }
        } else {
            // RG string: next value at most mx (= number of distinct values used), below lv
            let lim = std::cmp::min(mx as usize, p.lv - 1) as u8;
            for v in (0..=lim).rev() {
                let mut b = a; b[pos] = v;
                stack.push((b, pos + 1, std::cmp::max(mx, v + 1)));
            }
        }
    }
    let ncomp_total: u128 = cnt_check;
    println!("n={} RG strings {} ; canonical long parts with completions {} ; row reps {} ; total rows {} ; (sum of short orbit sizes {} = completions {})",
             n, nrg, n_lcanon, reps_out.len(), total_rows, ncomp_total, tot_comps);
    // verify each rep
    for (r, _) in reps_out.iter() { assert!(row_ok(&g, &p, r)); }
    let mut f = fs::File::create(format!("{}/reps_{}.txt", dir, n)).unwrap();
    for (r, _) in reps_out.iter() { writeln!(f, "{}", row_str(&p, r)).unwrap(); }
}

// ---------- step 2/3: compatible rows and cliques ----------
struct Res { n2: usize, n3: usize, n4: usize, n5: usize, rows: Vec<Row>, cliques: Vec<Vec<usize>> }

fn compat_rows(g: &Grp, p: &Par, r1: &Row) -> Vec<Row> {
    // short side table
    let opts = short_opts(g, p);
    let mut per_o: Vec<Vec<([u8; 4], [u8; 12], [u8; 12])>> = vec![];
    for o in 0..p.ns {
        let mut v = vec![];
        for op in opts.iter() {
            if (0..4).any(|c| op[c] == r1.s[o][c]) { continue; }
            let mut d = [0u8; 12]; let mut cc = [0u8; 12];
            for u in 1..12 { d[u] = e_short(g, u, op, op) as u8; cc[u] = e_short(g, u, &r1.s[o], op) as u8; }
            v.push((*op, d, cc));
        }
        per_o.push(v);
    }
    let key = |d: &[u8; 12], c: &[u8; 12]| -> u64 { let mut k = 0u64; for u in 1..12 { k = k * 5 + d[u] as u64; } for u in 1..12 { k = k * 5 + c[u] as u64; } k };
    let mut table: HashMap<u64, Vec<[[u8; 4]; 2]>> = HashMap::new();
    if p.ns == 1 {
        for (op, d, c) in per_o[0].iter() {
            if (1..12).any(|u| d[u] > 4 || c[u] > 4) { continue; }
            table.entry(key(d, c)).or_default().push([*op, [0; 4]]);
        }
    } else {
        for (oa, da, ca) in per_o[0].iter() { for (ob, db, cb) in per_o[1].iter() {
            let mut d = [0u8; 12]; let mut c = [0u8; 12]; let mut bad = false;
            for u in 1..12 { d[u] = da[u] + db[u]; c[u] = ca[u] + cb[u]; if d[u] > 4 || c[u] > 4 { bad = true; break; } }
            if bad { continue; }
            table.entry(key(&d, &c)).or_default().push([*oa, *ob]);
        }}
    }
    // min short contribution per u (for pruning)
    let mut mind = [99u8; 12]; let mut minc = [99u8; 12];
    {
        // compute from table keys is awkward; compute directly
        if p.ns == 1 {
            for (_, d, c) in per_o[0].iter() { for u in 1..12 { mind[u] = mind[u].min(d[u]); minc[u] = minc[u].min(c[u]); } }
        } else {
            let mut m0d = [99u8; 12]; let mut m0c = [99u8; 12]; let mut m1d = [99u8; 12]; let mut m1c = [99u8; 12];
            for (_, d, c) in per_o[0].iter() { for u in 1..12 { m0d[u] = m0d[u].min(d[u]); m0c[u] = m0c[u].min(c[u]); } }
            for (_, d, c) in per_o[1].iter() { for u in 1..12 { m1d[u] = m1d[u].min(d[u]); m1c[u] = m1c[u].min(c[u]); } }
            for u in 1..12 { mind[u] = m0d[u] + m1d[u]; minc[u] = m0c[u] + m1c[u]; }
        }
    }
    let mut capd = [0u8; 12]; let mut capc = [0u8; 12];
    for u in 1..12 { capd[u] = 4u8.saturating_sub(mind[u]); capc[u] = 4u8.saturating_sub(minc[u]); if mind[u] > 4 || minc[u] > 4 { return vec![]; } }
    // long DFS
    let mut out = vec![];
    let mut l2 = [0u8; 12];
    let mut d = [0u8; 12]; let mut c = [0u8; 12];
    let mut pos_of: Vec<Vec<usize>> = vec![vec![]; p.lv];
    for x in 0..12 { pos_of[r1.l[x] as usize].push(x); }
    fn dfs(g: &Grp, p: &Par, r1: &Row, x: usize, l2: &mut [u8; 12], d: &mut [u8; 12], c: &mut [u8; 12],
           capd: &[u8; 12], capc: &[u8; 12], pos_of: &Vec<Vec<usize>>, table: &HashMap<u64, Vec<[[u8; 4]; 2]>>, out: &mut Vec<Row>) {
        if x == 12 {
            let mut k = 0u64;
            for u in 1..12 { k = k * 5 + (4 - d[u]) as u64; }
            for u in 1..12 { k = k * 5 + (4 - c[u]) as u64; }
            if let Some(l) = table.get(&k) { for s in l { out.push(Row { l: *l2, s: *s }); } }
            return;
        }
        for v in 0..p.lv as u8 {
            if v == r1.l[x] { continue; }
            let mut touched: Vec<(bool, usize)> = Vec::with_capacity(16);
            let mut bad = false;
            for gg in pos_of[v as usize].iter() {
                let u = g.mul[*gg][g.inv[x] as usize] as usize;
                c[u] += 1; touched.push((false, u));
                if c[u] > capc[u] { bad = true; }
            }
            if !bad {
                for y in 0..x {
                    if l2[y] == v {
                        let u = g.mul[x][g.inv[y] as usize] as usize;
                        let ui = g.inv[u] as usize;
                        d[u] += 1; touched.push((true, u));
                        d[ui] += 1; touched.push((true, ui));
                        if d[u] > capd[u] || d[ui] > capd[ui] { bad = true; break; }
                    }
                }
            }
            if !bad {
                l2[x] = v;
                dfs(g, p, r1, x + 1, l2, d, c, capd, capc, pos_of, table, out);
            }
            for (isd, u) in touched { if isd { d[u] -= 1; } else { c[u] -= 1; } }
        }
    }
    dfs(g, p, r1, 0, &mut l2, &mut d, &mut c, &capd, &capc, &pos_of, &table, &mut out);
    out
}

fn solve_rep(g: &Grp, p: &Par, r1: &Row) -> Res {
    let rows = compat_rows(g, p, r1);
    for r in rows.iter() { assert!(row_ok(g, p, r) && pair_ok(g, p, r1, r), "bad compat row"); }
    let m = rows.len();
    let mut adj = vec![vec![false; m]; m];
    let mut n3 = 0;
    for i in 0..m { for j in i + 1..m { if pair_ok(g, p, &rows[i], &rows[j]) { adj[i][j] = true; adj[j][i] = true; n3 += 1; } } }
    let mut n4 = 0; let mut n5 = 0; let mut cliques = vec![];
    for i in 0..m { for j in i + 1..m { if !adj[i][j] { continue; }
        for k in j + 1..m { if !(adj[i][k] && adj[j][k]) { continue; }
            n4 += 1;
            if p.lv == 4 { cliques.push(vec![i, j, k]); }
            for l in k + 1..m { if adj[i][l] && adj[j][l] && adj[k][l] { n5 += 1; if p.lv == 5 { cliques.push(vec![i, j, k, l]); } } }
        }
    }}
    if p.lv == 3 { for i in 0..m { for j in i + 1..m { if adj[i][j] { cliques.push(vec![i, j]); } } } }
    Res { n2: m, n3, n4, n5, rows, cliques }
}

fn search(n: usize, dir: &str, threads: usize, chunk: usize) {
    let p = par_of(n);
    let reps: Vec<Row> = fs::read_to_string(format!("{}/reps_{}.txt", dir, n)).unwrap().lines().filter(|l| !l.trim().is_empty()).map(|l| row_parse(&p, l)).collect();
    let outdir = format!("{}/out{}", dir, n);
    fs::create_dir_all(&outdir).unwrap();
    let nch = (reps.len() + chunk - 1) / chunk;
    let next = Arc::new(AtomicUsize::new(0));
    let reps = Arc::new(reps);
    let mut hs = vec![];
    for _ in 0..threads {
        let next = next.clone(); let reps = reps.clone(); let outdir = outdir.clone();
        hs.push(std::thread::spawn(move || {
            let g = Grp::new();
            loop {
                let ci = next.fetch_add(1, Ordering::SeqCst);
                if ci >= nch { break; }
                let fname = format!("{}/chunk_{:05}.txt", outdir, ci);
                if fs::metadata(&fname).is_ok() { continue; }
                let t0 = std::time::Instant::now();
                let mut s = String::new();
                for ri in ci * chunk..std::cmp::min((ci + 1) * chunk, reps.len()) {
                    let r = &reps[ri];
                    let res = solve_rep(&g, &p, r);
                    s.push_str(&format!("rep {} n2 {} n3 {} n4 {} n5 {}\n", ri, res.n2, res.n3, res.n4, res.n5));
                    if res.n4 > 0 || p.lv == 4 {
                        // record triples (for planted test) / full arrays for n=16
                        for i in 0..res.rows.len() { s.push_str(&format!("row {} {} | {}\n", ri, i, row_str(&p, &res.rows[i]))); }
                        for cl in res.cliques.iter() { s.push_str(&format!("clique {} {:?}\n", ri, cl)); }
                    }
                }
                s.push_str(&format!("done {:.1}s\n", t0.elapsed().as_secs_f64()));
                let tmp = format!("{}.tmp", fname);
                fs::write(&tmp, s).unwrap();
                fs::rename(&tmp, &fname).unwrap();
                let _ = fs::write(format!("{}/progress.txt", outdir), format!("last chunk {} of {}\n", ci, nch));
            }
        }));
    }
    for h in hs { h.join().unwrap(); }
    summarize(n, dir, reps.len(), chunk);
}

fn summarize(n: usize, dir: &str, nreps: usize, chunk: usize) {
    let outdir = format!("{}/out{}", dir, n);
    let nch = (nreps + chunk - 1) / chunk;
    let (mut a2, mut a3, mut a4, mut a5, mut done, mut secs) = (0u64, 0u64, 0u64, 0u64, 0usize, 0f64);
    let mut seen = 0usize;
    let mut maxdepth = vec![0u64; 6];
    for ci in 0..nch {
        let fname = format!("{}/chunk_{:05}.txt", outdir, ci);
        if let Ok(s) = fs::read_to_string(&fname) {
            done += 1;
            for l in s.lines() {
                let w: Vec<&str> = l.split_whitespace().collect();
                if w.len() >= 10 && w[0] == "rep" {
                    seen += 1;
                    let (b, c, d, e): (u64, u64, u64, u64) = (w[3].parse().unwrap(), w[5].parse().unwrap(), w[7].parse().unwrap(), w[9].parse().unwrap());
                    a2 += b; a3 += c; a4 += d; a5 += e;
                    let depth = if e > 0 { 5 } else if d > 0 { 4 } else if c > 0 { 3 } else if b > 0 { 2 } else { 1 };
                    maxdepth[depth] += 1;
                }
                if w.len() >= 2 && w[0] == "done" { secs += w[1].trim_end_matches('s').parse::<f64>().unwrap(); }
            }
        }
    }
    println!("n={} chunks done {}/{} reps {}/{} | compatible rows (row2) {} | compatible pairs (row3 sets) {} | triples (row4 sets) {} | quads (row5 sets) {} | reps by max rows {:?} | cpu {:.0}s",
             n, done, nch, seen, nreps, a2, a3, a4, a5, &maxdepth[1..], secs);
}

// ---------- tests ----------
struct Rng(u64);
impl Rng { fn next(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 } fn below(&mut self, n: usize) -> usize { (self.next() % n as u64) as usize } }

fn rand_row(g: &Grp, p: &Par, rng: &mut Rng) -> Row {
    let mut r = Row { l: [0; 12], s: [[0; 4]; 2] };
    for x in 0..12 { r.l[x] = rng.below(p.lv) as u8; }
    for o in 0..p.ns { for c in 0..4 { let vs = short_vals(g, p, c); r.s[o][c] = vs[rng.below(vs.len())]; } }
    r
}

fn test_invariance(n: usize) {
    let g = Grp::new(); let p = par_of(n);
    let trs = all_tr(&p);
    let mut rng = Rng(0x1234567);
    let mut nt = 0;
    for _ in 0..2000 {
        let a = rand_row(&g, &p, &mut rng); let b = rand_row(&g, &p, &mut rng);
        let t = trs[rng.below(trs.len())];
        let ta = apply(&g, &p, &t, &a); let tb = apply(&g, &p, &t, &b);
        // structural validity of images
        for o in 0..p.ns { for c in 0..4 { let v = ta.s[o][c]; if v < 12 { assert_eq!(g.cos[v as usize] as usize, c); } } }
        let phi = &g.auts[t.phi];
        for u in 0..12 { assert_eq!(e_u(&g, &p, phi[u] as usize, &ta, &tb), e_u(&g, &p, u, &a, &b)); }
        nt += 1;
    }
    // group closure sanity: composition of two Tr maps equals some Tr (checked on a random row) -- size check only
    println!("invariance test n={} : {} random cases OK, |Tr| = {}", n, nt, trs.len());
}

// find a transformation t and level order putting array into (rep, clique) form
fn check_array(n: usize, dir: &str, file: &str) {
    let g = Grp::new(); let p = par_of(n);
    let arr: Vec<Row> = fs::read_to_string(file).unwrap().lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(|l| row_parse(&p, l)).collect();
    assert_eq!(arr.len(), p.lv);
    for i in 0..p.lv { println!("row {} ok: {}", i, row_ok(&g, &p, &arr[i])); for j in 0..p.lv { if i != j { assert!(pair_ok(&g, &p, &arr[i], &arr[j]), "pair {} {} fails", i, j); } } }
    println!("array satisfies all equations");
    let reps: Vec<Row> = fs::read_to_string(format!("{}/reps_{}.txt", dir, n)).unwrap().lines().filter(|l| !l.trim().is_empty()).map(|l| row_parse(&p, l)).collect();
    let rset: HashMap<Row, usize> = reps.iter().enumerate().map(|(i, r)| (*r, i)).collect();
    let trs = all_tr(&p);
    let mut found_any = false;
    for i in 0..p.lv {
        for t in trs.iter() {
            let q = apply(&g, &p, t, &arr[i]);
            if let Some(ri) = rset.get(&q) {
                let others: HashSet<Row> = (0..p.lv).filter(|j| *j != i).map(|j| apply(&g, &p, t, &arr[j])).collect();
                let res = solve_rep(&g, &p, &reps[*ri]);
                let mut hit = false;
                for cl in res.cliques.iter() {
                    let s: HashSet<Row> = cl.iter().map(|k| res.rows[*k]).collect();
                    if s == others { hit = true; }
                }
                println!("row {} -> rep {} ; search for this rep: n2 {} cliques {} ; contains the image of the array: {}", i, ri, res.n2, res.cliques.len(), hit);
                found_any |= hit;
                break;
            }
        }
    }
    println!("CHECK {}", if found_any { "PASS" } else { "FAIL" });
}

// planted: take reps with a recorded triple/clique, transform randomly, re-canonicalise and re-search
fn plant(n: usize, dir: &str, nt: usize, seed: u64) {
    let g = Grp::new(); let p = par_of(n);
    let reps: Vec<Row> = fs::read_to_string(format!("{}/reps_{}.txt", dir, n)).unwrap().lines().filter(|l| !l.trim().is_empty()).map(|l| row_parse(&p, l)).collect();
    let rset: HashMap<Row, usize> = reps.iter().enumerate().map(|(i, r)| (*r, i)).collect();
    // collect planted sets: rep + compatible rows forming a clique of size k (largest available)
    let outdir = format!("{}/out{}", dir, n);
    let mut sets: Vec<Vec<Row>> = vec![];
    let mut rows_of: HashMap<(usize, usize), Row> = HashMap::new();
    for e in fs::read_dir(&outdir).unwrap() {
        let s = fs::read_to_string(e.unwrap().path()).unwrap();
        for l in s.lines() {
            if l.starts_with("row ") {
                let (a, b) = l.split_once('|').unwrap();
                let w: Vec<usize> = a.split_whitespace().skip(1).map(|x| x.parse().unwrap()).collect();
                rows_of.insert((w[0], w[1]), row_parse(&p, b));
            }
        }
        for l in s.lines() {
            if l.starts_with("clique ") {
                let w: Vec<&str> = l.splitn(3, ' ').collect();
                let ri: usize = w[1].parse().unwrap();
                let ids: Vec<usize> = w[2].trim_matches(|c| c == '[' || c == ']').split(',').map(|x| x.trim().parse().unwrap()).collect();
                let mut v = vec![reps[ri]];
                for k in ids { v.push(rows_of[&(ri, k)]); }
                sets.push(v);
            }
        }
    }
    // for n=20 no cliques of size 4 are recorded unless found; use triples from n4 records instead
    if sets.is_empty() {
        // reps with compatible pairs (n3 > 0): rep + the two rows
        for e in fs::read_dir(&outdir).unwrap() {
            let s = fs::read_to_string(e.unwrap().path()).unwrap();
            for l in s.lines() {
                let w: Vec<&str> = l.split_whitespace().collect();
                if w.len() >= 10 && w[0] == "rep" && w[5] != "0" {
                    let ri: usize = w[1].parse().unwrap();
                    let res = solve_rep(&g, &p, &reps[ri]);
                    for i in 0..res.rows.len() { for j in i + 1..res.rows.len() {
                        if pair_ok(&g, &p, &res.rows[i], &res.rows[j]) { sets.push(vec![reps[ri], res.rows[i], res.rows[j]]); }
                    }}
                }
            }
        }
    }
    println!("planted candidate sets: {}", sets.len());
    let trs = all_tr(&p);
    let mut rng = Rng(seed);
    let mut pass = 0; let mut tried = 0;
    for _ in 0..nt {
        if sets.is_empty() { break; }
        let set = &sets[rng.below(sets.len())];
        let t = trs[rng.below(trs.len())];
        let img: Vec<Row> = set.iter().map(|r| apply(&g, &p, &t, r)).collect();
        let pick = rng.below(img.len());
        // canonicalise img[pick]: search transformation to a rep
        let mut ok = false;
        for t2 in trs.iter() {
            let q = apply(&g, &p, t2, &img[pick]);
            if let Some(ri) = rset.get(&q) {
                let others: Vec<Row> = (0..img.len()).filter(|j| *j != pick).map(|j| apply(&g, &p, t2, &img[j])).collect();
                let res = solve_rep(&g, &p, &reps[*ri]);
                let rs: HashSet<Row> = res.rows.iter().cloned().collect();
                ok = others.iter().all(|r| rs.contains(r));
                break;
            }
        }
        tried += 1; if ok { pass += 1; }
    }
    println!("planted test: {}/{} passed", pass, tried);
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let dir = ".";
    match a[1].as_str() {
        "test" => { test_invariance(20); test_invariance(16); }
        "reps" => reps(a[2].parse().unwrap(), dir),
        "search" => search(a[2].parse().unwrap(), dir, a[3].parse().unwrap(), a[4].parse().unwrap()),
        "summ" => { let n: usize = a[2].parse().unwrap(); let p = par_of(n); let nr = fs::read_to_string(format!("{}/reps_{}.txt", dir, n)).unwrap().lines().filter(|l| !l.trim().is_empty()).count(); let _ = p; summarize(n, dir, nr, a[3].parse().unwrap()); }
        "check" => check_array(a[2].parse().unwrap(), dir, &a[3]),
        "plant" => plant(a[2].parse().unwrap(), dir, a[3].parse().unwrap(), a[4].parse().unwrap()),
        "one" => { let n: usize = a[2].parse().unwrap(); let p = par_of(n); let g = Grp::new();
            let reps: Vec<Row> = fs::read_to_string(format!("{}/reps_{}.txt", dir, n)).unwrap().lines().filter(|l| !l.trim().is_empty()).map(|l| row_parse(&p, l)).collect();
            let i: usize = a[3].parse().unwrap(); let t0 = std::time::Instant::now(); let r = solve_rep(&g, &p, &reps[i]);
            println!("rep {} n2 {} n3 {} n4 {} n5 {} {:.2}s", i, r.n2, r.n3, r.n4, r.n5, t0.elapsed().as_secs_f64()); }
        _ => panic!("mode"),
    }
}
