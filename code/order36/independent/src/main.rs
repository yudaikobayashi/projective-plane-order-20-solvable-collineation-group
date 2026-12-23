mod canon;
mod engine;
mod engine2;
mod grp;
mod irr;
mod pg8;
mod stagea;
mod stageb;
mod rows;

use engine::{Inst, QData, V};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

fn run(ins: &Inst) -> engine::Res {
    if std::env::var("ENGINE1").is_ok() { engine::search(ins) } else if std::env::var("ENGINE2").is_ok() { engine2::search2(ins) } else if ins.qd.g.ord == 6 && std::env::var("NOROWS").is_err() { rows::search_rows(ins) } else { engine2::search2(ins) }
}

fn fact(k: usize) -> u128 {
    (1..=k as u128).product()
}

fn read_classes(path: &str, r: usize) -> Vec<Vec<Vec<i64>>> {
    let s = std::fs::read_to_string(path).unwrap();
    s.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let v: Vec<i64> = l.split_whitespace().next().unwrap().split(',').map(|x| x.parse().unwrap()).collect();
            v.chunks(r).map(|c| c.to_vec()).collect()
        })
        .collect()
}

fn cmd_stagea(m: usize, out: &str) {
    let p = stagea::Par::new(m);
    let t0 = std::time::Instant::now();
    let sols = stagea::enumerate(&p);
    eprintln!("raw doubly-lex solutions: {} ({:.1}s)", sols.len(), t0.elapsed().as_secs_f64());
    let mut cls: BTreeMap<Vec<i64>, u64> = BTreeMap::new();
    for s in &sols {
        let (c, a) = canon::canon(s);
        cls.insert(c, a);
    }
    let g = (fact(2) * fact(p.r - 2)) * (fact(2) * fact(p.r - 2));
    let labeled: u128 = cls.values().map(|&a| g / a as u128).sum();
    let mut clt: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut selfdual = 0;
    for (c, _) in &cls {
        let mat: Vec<Vec<i64>> = c.chunks(p.r).map(|x| x.to_vec()).collect();
        let (ct, _) = canon::canon(&canon::transpose(&mat));
        if &ct == c {
            selfdual += 1;
        }
        clt.insert(if &ct > c { ct } else { c.clone() });
    }
    eprintln!(
        "classes (row/col perms in blocks): {}; labeled (e,f positions fixed): {}; classes incl. transpose: {}; self-transpose classes: {}",
        cls.len(), labeled, clt.len(), selfdual
    );
    let mut f = std::fs::File::create(out).unwrap();
    for (c, a) in &cls {
        let s: Vec<String> = c.iter().map(|x| x.to_string()).collect();
        writeln!(f, "{} aut={}", s.join(","), a).unwrap();
    }
}

/// QData for Q = K/Z.
fn qdata(kname: &str, zsub: &Vec<usize>, m: i32) -> QData {
    let (k, mbar, ubar) = grp::kgroup(kname);
    let (q, proj) = k.quotient(zsub);
    let mut in_t = vec![false; q.ord];
    for &x in &mbar {
        in_t[proj[x]] = true;
    }
    assert!(!in_t[proj[ubar]]);
    QData { g: q, z: zsub.len() as i32, in_t, n: 2 * m + 2, m }
}

fn sgn(x: i32) -> (i32, i32) {
    // coset totals for the cells (1,j)/(i,1) from eps/phi
    match x {
        1 => (0, 1),
        -1 => (1, 0),
        _ => (1, 1),
    }
}

/// Build instance from S (r x r, S-index) and optional fixed coset totals ptot[i][j] (S-index).
fn make_inst<'a>(qd: &'a QData, s: &Vec<Vec<i64>>, ptot: Option<&Vec<Vec<(i32, i32)>>>) -> Inst<'a> {
    let rr = s.len();
    let r = rr + 2;
    let m = qd.m;
    let mut eps = vec![0; r];
    eps[2] = 1;
    eps[3] = -1;
    let phi = eps.clone();
    let mut tot = vec![vec![Vec::new(); r]; r];
    tot[1][1] = vec![(1, 1)];
    for j in 2..r {
        tot[1][j] = vec![sgn(phi[j])];
        tot[j][1] = vec![sgn(eps[j])];
    }
    for i in 2..r {
        for j in 2..r {
            let a = s[i - 2][j - 2] as i32;
            tot[i][j] = match ptot {
                Some(pt) => vec![pt[i - 2][j - 2]],
                None => (0..=a).filter(|&p| p <= m && a - p <= m).map(|p| (p, a - p)).collect(),
            };
        }
    }
    Inst { qd, r, eps, phi, tot, max_sols: usize::MAX, node_limit: u64::MAX }
}

fn coset_tot(qd: &QData, v: &V) -> (i32, i32) {
    let p: i32 = (0..qd.g.ord).filter(|&x| qd.in_t[x]).map(|x| v[x]).sum();
    let q: i32 = (0..qd.g.ord).filter(|&x| !qd.in_t[x]).map(|x| v[x]).sum();
    (p, q)
}

fn project(qd_k: &QData, qd_q: &QData, kname: &str, zsub: &Vec<usize>, e: &Vec<Vec<V>>) -> Vec<Vec<V>> {
    let (k, _, _) = grp::kgroup(kname);
    let (_, proj) = k.quotient(zsub);
    let _ = qd_k;
    e.iter()
        .map(|row| {
            row.iter()
                .map(|v| {
                    let mut o = vec![0; qd_q.g.ord];
                    for x in 0..v.len() {
                        o[proj[x]] += v[x];
                    }
                    o
                })
                .collect()
        })
        .collect()
}

/// encode (S, d) for canonical classes: entry = a*100 + d + 50
fn sd_key(s: &Vec<Vec<i64>>, d: &Vec<Vec<i64>>) -> Vec<i64> {
    let r = s.len();
    let mut best: Option<Vec<i64>> = None;
    for sign in [1i64, -1] {
        for tr in [false, true] {
            let mut mat: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| s[i][j] * 100 + sign * d[i][j] + 50).collect()).collect();
            if tr {
                mat = canon::transpose(&mat);
            }
            let (c, _) = canon::canon(&mat);
            if best.as_ref().map_or(true, |b| &c > b) {
                best = Some(c);
            }
        }
    }
    best.unwrap()
}

fn sd_key_notr(s: &Vec<Vec<i64>>, d: &Vec<Vec<i64>>) -> Vec<i64> {
    let r = s.len();
    let mut best: Option<Vec<i64>> = None;
    for sign in [1i64, -1] {
        let mat: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| s[i][j] * 100 + sign * d[i][j] + 50).collect()).collect();
        let (c, _) = canon::canon(&mat);
        if best.as_ref().map_or(true, |b| &c > b) {
            best = Some(c);
        }
    }
    best.unwrap()
}

/// stage B on all S classes in `ain`; writes classes of (S,d) to `out`.
fn cmd_stageb(m: usize, ain: &str, out: &str) {
    let r = m + 1;
    let ss = read_classes(ain, r);
    let mbar: Vec<usize> = (0..m).collect();
    let kname = if m == 9 { "Z36" } else { "Z12" };
    let qd = qdata(kname, &mbar, m as i32);
    let mut cls: BTreeMap<Vec<i64>, (usize, Vec<Vec<i64>>)> = BTreeMap::new();
    let mut cls_notr: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut cls_perm: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut perm_reps: Vec<(usize, Vec<Vec<i64>>)> = Vec::new();
    let mut cls_perm_tr: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut total_pairs = 0usize;
    let mut s_with = 0usize;
    let mut log = std::fs::File::create(format!("{}.log", out)).unwrap();
    for (si, s) in ss.iter().enumerate() {
        let t0 = std::time::Instant::now();
        let dl: Vec<Vec<Vec<i64>>> = if std::env::var("ENGINEB").is_ok() {
            let ins = make_inst(&qd, s, None);
            let res = run(&ins);
            assert!(res.complete);
            res.sols.iter().map(|sol| (0..r).map(|i| (0..r).map(|j| (sol[i + 2][j + 2][0] - sol[i + 2][j + 2][1]) as i64).collect()).collect()).collect()
        } else {
            stageb::enumerate_d(s, m as i64)
        };
        total_pairs += dl.len();
        if !dl.is_empty() {
            s_with += 1;
        }
        for d in dl.iter() {
            let d = d.clone();
            let key = sd_key(s, &d);
            cls_notr.insert(sd_key_notr(s, &d));
            {
                let mat: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| s[i][j] * 100 + d[i][j] + 50).collect()).collect();
                let (c1, _) = canon::canon(&mat);
                let (c2, _) = canon::canon(&canon::transpose(&mat));
                if cls_perm.insert(c1.clone()) { perm_reps.push((si, d.clone())); }
                cls_perm_tr.insert(if c2 > c1 { c2 } else { c1 });
            }
            cls.entry(key).or_insert((si, d));
        }
        writeln!(log, "S{} dsols={} {:.2}s", si, dl.len(), t0.elapsed().as_secs_f64()).unwrap();
    }
    eprintln!(
        "stageB m={}: S classes {}, S with d {}, (S rep, d) pairs {}, (S,d) classes (perm+sign) {}, (perm+sign+transpose) {}",
        m, ss.len(), s_with, total_pairs, cls_notr.len(), cls.len()
    );
    eprintln!("  (S,d) classes under perms only: {}, perms+transpose (no sign): {}", cls_perm.len(), cls_perm_tr.len());
    {
        let mut f = std::fs::File::create(format!("{}.perm", out)).unwrap();
        for (si, d) in &perm_reps {
            let sv: Vec<String> = ss[*si].iter().flatten().map(|x| x.to_string()).collect();
            let dv: Vec<String> = d.iter().flatten().map(|x| x.to_string()).collect();
            writeln!(f, "{} {}", sv.join(","), dv.join(",")).unwrap();
        }
    }
    let mut f = std::fs::File::create(out).unwrap();
    for (_, (si, d)) in &cls {
        let s = &ss[*si];
        let sv: Vec<String> = s.iter().flatten().map(|x| x.to_string()).collect();
        let dv: Vec<String> = d.iter().flatten().map(|x| x.to_string()).collect();
        writeln!(f, "{} {}", sv.join(","), dv.join(",")).unwrap();
    }
}

fn read_b(path: &str, r: usize) -> Vec<(Vec<Vec<i64>>, Vec<Vec<i64>>)> {
    let s = std::fs::read_to_string(path).unwrap();
    s.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let mut it = l.split_whitespace();
            let a: Vec<i64> = it.next().unwrap().split(',').map(|x| x.parse().unwrap()).collect();
            let d: Vec<i64> = it.next().unwrap().split(',').map(|x| x.parse().unwrap()).collect();
            (a.chunks(r).map(|c| c.to_vec()).collect(), d.chunks(r).map(|c| c.to_vec()).collect())
        })
        .collect()
}

fn ptot_of(s: &Vec<Vec<i64>>, d: &Vec<Vec<i64>>) -> Vec<Vec<(i32, i32)>> {
    let r = s.len();
    (0..r)
        .map(|i| (0..r).map(|j| (((s[i][j] + d[i][j]) / 2) as i32, ((s[i][j] - d[i][j]) / 2) as i32)).collect())
        .collect()
}

/// stage C: for each (S,d) class in bfile, search at Q = K/Z. Resumable via done file.
fn cmd_stagec(m: usize, kname: &str, zsub: &Vec<usize>, bfile: &str, done: &str, lo: usize, hi: usize) {
    let r = m + 1;
    let qd = qdata(kname, zsub, m as i32);
    let bs = read_b(bfile, r);
    let mut finished: BTreeSet<usize> = BTreeSet::new();
    if let Ok(s) = std::fs::read_to_string(done) {
        for l in s.lines() {
            if let Some(x) = l.split_whitespace().next() {
                if let Ok(v) = x.parse::<usize>() {
                    finished.insert(v);
                }
            }
        }
    }
    for idx in lo..hi.min(bs.len()) {
        if finished.contains(&idx) {
            continue;
        }
        let (s, d) = &bs[idx];
        let pt = ptot_of(s, d);
        let mut ins = make_inst(&qd, s, Some(&pt));
        ins.max_sols = 1000;
        let t0 = std::time::Instant::now();
        let res = run(&ins);
        let line = format!(
            "{} sols={} complete={} nodes={} {:.1}s Q={} |Q|={}{}",
            idx, res.sols.len(), res.complete, res.nodes, t0.elapsed().as_secs_f64(), kname, qd.g.ord,
            if std::env::var("SLOWCHECK").is_ok() { format!(" slowchecked={}", res.hist[r + 3]) } else { String::new() }
        );
        let mut f = std::fs::OpenOptions::new().create(true).append(true).open(done).unwrap();
        writeln!(f, "{}", line).unwrap();
        if !res.sols.is_empty() {
            let mut g = std::fs::OpenOptions::new().create(true).append(true).open(format!("{}.sols", done)).unwrap();
            writeln!(g, "{} {:?}", idx, res.sols[0]).unwrap();
        }
        eprintln!("{}", line);
    }
}

fn cmd_pg8() {
    let (e, desc) = pg8::kdata();
    println!("PG(2,8) control: {}", desc);
    let m = 3;
    // Q = K (Z trivial)
    let qk = qdata("Z12", &vec![0], m);
    let bad = engine::check_all(&qk, &e);
    println!("[1] equations at Q=K (Z12/<t> = Z6, z=1) on the real plane: {} violations {:?}", bad.len(), &bad[..bad.len().min(5)]);
    // Q = K/Mbar
    let mbar = vec![0, 1, 2];
    let qb = qdata("Z12", &mbar, m);
    let eb = project(&qk, &qb, "Z12", &mbar, &e);
    let bad = engine::check_all(&qb, &eb);
    println!("[2] equations at Q=K/Mbar (z=3) on the projected plane: {} violations", bad.len());
    // S from the plane
    let r = 4;
    let s: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| e[i + 2][j + 2].iter().sum::<i32>() as i64).collect()).collect();
    let d: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| (eb[i + 2][j + 2][0] - eb[i + 2][j + 2][1]) as i64).collect()).collect();
    println!("    plane S = {:?}  d = {:?}", s, d);
    println!("    eps (E_i0) = {:?} phi (E_0j) = {:?}", (2..6).map(|i| e[i][0].clone()).collect::<Vec<_>>(), (2..6).map(|j| e[0][j].clone()).collect::<Vec<_>>());
    let (cs, _) = canon::canon(&s);
    let ac = read_classes("../a_m3.txt", r);
    let found = ac.iter().any(|x| canon::canon(x).0 == cs);
    println!("[3] plane's S is among stage-A classes: {}", found);
    // stage B on the plane's own S
    let ins = make_inst(&qb, &s, None);
    let res = run(&ins);
    let dl: Vec<Vec<Vec<i64>>> = res
        .sols
        .iter()
        .map(|sol| (0..r).map(|i| (0..r).map(|j| (sol[i + 2][j + 2][0] - sol[i + 2][j + 2][1]) as i64).collect()).collect())
        .collect();
    println!("[4] stage B on plane's S: {} d-solutions, plane's d among them: {}", dl.len(), dl.contains(&d));
    let mut dr = stageb::enumerate_d(&s, 3);
    let mut dl2 = dl.clone();
    dr.sort(); dl2.sort();
    println!("    row-based stage B gives {} d; identical set to the group-ring engine: {}", dr.len(), dr == dl2);
    // stage C at Q = K (full) with plane's (S,d): plane's E must appear
    let pt = ptot_of(&s, &d);
    let ins = make_inst(&qk, &s, Some(&pt));
    let res = run(&ins);
    let has = res.sols.iter().any(|x| x == &e);
    let gps = engine::sym_perms(&qk);
    let in_orbit = res.sols.iter().filter(|x| gps.iter().any(|g| &engine::apply_sym(&qk, g, &e) == *x)).count();
    println!("    symmetry group size {}, found solutions lying in the G-orbit of the real plane: {}", gps.len(), in_orbit);
    println!("[5] planted: search at Q=K with plane's (S,d): {} solutions (complete={}), real plane among them: {} (MITM right entries {})", res.sols.len(), res.complete, has, res.right_entries);
    // free: all stage-A classes -> stage B -> Q=K for Z12 and Dic3
    for kname in ["Z12", "Dic3"] {
        let qkk = qdata(kname, &vec![0], m);
        let mut tot_b = 0;
        let mut tot_c = 0;
        let mut std_bad = 0;
        let mut sym_bad = 0;
        let mut sym_n = 0;
        for sa in &ac {
            let rb = run(&make_inst(&qb, sa, None));
            for sol in &rb.sols {
                tot_b += 1;
                let dd: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| (sol[i + 2][j + 2][0] - sol[i + 2][j + 2][1]) as i64).collect()).collect();
                let pt = ptot_of(sa, &dd);
                let rc = run(&make_inst(&qkk, sa, Some(&pt)));
                tot_c += rc.sols.len();
                for sol in &rc.sols {
                    if !std_check(&qkk, sol) { std_bad += 1; }
                    // symmetry checks used for class reduction (LOG section 3): transpose (E -> E^{*T}) and sign
                    let rr = sol.len();
                    let tr: Vec<Vec<V>> = (0..rr).map(|i| (0..rr).map(|j| qkk.star(&sol[j][i])).collect()).collect();
                    if !engine::check_all(&qkk, &tr).is_empty() { sym_bad += 1; }
                    let ub = (0..qkk.g.ord).find(|&x| !qkk.in_t[x] && qkk.g.mul[x][x] == 0).unwrap();
                    let rmul = |v: &V, g: usize| -> V { let mut o = vec![0; v.len()]; for x in 0..v.len() { o[qkk.g.mul[x][g]] += v[x]; } o };
                    let lmul = |v: &V, g: usize| -> V { let mut o = vec![0; v.len()]; for x in 0..v.len() { o[qkk.g.mul[g][x]] += v[x]; } o };
                    let mut sg = sol.clone();
                    for i in 2..rr { for j in 0..rr { sg[i][j] = rmul(&sol[i][j], ub); } }
                    for i in 0..rr { for j in 0..2 { sg[i][j] = lmul(&sg[i][j], ub); } }
                    if !engine::check_all(&qkk, &sg).is_empty() { sym_bad += 1; }
                    sym_n += 1;
                }
            }
        }
        println!("[6] free chain K={} (n=8): stage-A classes {}, stage-B (S,d) {}, solutions at Q=K: {}, of which NOT an explicit STD_2[8;4]: {}; transpose/sign images checked {} x2, failures {}", kname, ac.len(), tot_b, tot_c, std_bad, sym_n, sym_bad);
    }
}

/// explicit STD check from E at Q = K (z = 1): build incidence, test N N^T = n I + 2 (J - G) and N^T N likewise
fn std_check(qd: &QData, e: &Vec<Vec<V>>) -> bool {
    let k = qd.g.ord;
    let r = e.len();
    let n = qd.n as i64;
    let ub = (0..k).find(|&x| !qd.in_t[x]).unwrap();
    // elements: (orbit, g) ; orbit 0 uses g in {0, ub}
    let mut el: Vec<(usize, usize)> = vec![(0, 0), (0, ub)];
    for i in 1..r { for g in 0..k { el.push((i, g)); } }
    // group label of element
    let grp = |o: usize, g: usize| -> usize { if o <= 1 { if qd.in_t[g] { 1000 } else { 1001 } } else { g } };
    let np = el.len();
    let mut inc = vec![vec![0i64; np]; np];
    for (a, &(i, g)) in el.iter().enumerate() {
        for (b, &(j, h)) in el.iter().enumerate() {
            let w = qd.g.mul[qd.g.inv[h]][g];
            inc[a][b] = if e[i][j][w] > 0 { 1 } else { 0 };
        }
    }
    for a in 0..np { for b in 0..np {
        let s1: i64 = (0..np).map(|c| inc[a][c] * inc[b][c]).sum();
        let s2: i64 = (0..np).map(|c| inc[c][a] * inc[c][b]).sum();
        let t = if a == b { n } else if grp(el[a].0, el[a].1) == grp(el[b].0, el[b].1) { 0 } else { 2 };
        if s1 != t || s2 != t { return false; }
    }}
    true
}

fn zsub_for(kname: &str, which: &str) -> Vec<usize> {
    // normal subgroups of order 3 in Mbar (elements of M encoded a + 3b for Z3^2, or x for Z9)
    match (kname, which) {
        ("Z36", _) | ("Z9x|Z4", _) => vec![0, 3, 6],
        (_, "a") => vec![0, 1, 2],     // <(1,0)>
        (_, "b") => vec![0, 3, 6],     // <(0,1)>
        (_, "c") => vec![0, 4, 8],     // <(1,1)>
        (_, "d") => vec![0, 5, 7],     // <(1,2)> = {0,(2,1)=5... }
        _ => panic!(),
    }
}

#[link(name = "kernel32")]
extern "system" {
    fn GetCurrentProcess() -> isize;
    fn SetPriorityClass(h: isize, c: u32) -> i32;
}

fn main() {
    unsafe { SetPriorityClass(GetCurrentProcess(), 0x40); } // IDLE_PRIORITY_CLASS
    let args: Vec<String> = std::env::args().collect();
    match args[1].as_str() {
        "stagea" => cmd_stagea(args[2].parse().unwrap(), &args[3]),
        "stageb" => cmd_stageb(args[2].parse().unwrap(), &args[3], &args[4]),
        "pg8" => cmd_pg8(),
        "stagec" => {
            // stagec m kname zwhich bfile donefile lo hi
            let m: usize = args[2].parse().unwrap();
            let z = zsub_for(&args[3], &args[4]);
            cmd_stagec(m, &args[3], &z, &args[5], &args[6], args[7].parse().unwrap(), args[8].parse().unwrap());
        }
        "chain" => {
            // chain m afile sidx : stage B on one S class then stage C (Z6 and S3) on each d, timing test
            let m: usize = args[2].parse().unwrap();
            let r = m + 1;
            let ss = read_classes(&args[3], r);
            let s0 = &ss[args[4].parse::<usize>().unwrap()];
            // optional reordering of rows/cols 2.. (S-index) by an heuristic: sum of candidate counts proxy = entries near 9 have few
            let mut rp: Vec<usize> = (0..r).collect();
            let mut cp: Vec<usize> = (0..r).collect();
            if let Ok(h) = std::env::var("REORD") {
                let w = |a: i64| -> i64 { let c = [1,3,6,10,12,12,10,6,3,1]; if a <= 9 { c[a as usize] } else { c[(18 - a) as usize] } };
                let cs: Vec<i64> = (0..r).map(|j| (0..r).map(|i| w(s0[i][j])).sum()).collect();
                let rs: Vec<i64> = (0..r).map(|i| (0..r).map(|j| w(s0[i][j])).sum()).collect();
                let mut tail: Vec<usize> = (2..r).collect();
                if h.contains('c') { tail.sort_by_key(|&j| cs[j]); cp = vec![0, 1]; cp.extend(tail.clone()); }
                let mut tail: Vec<usize> = (2..r).collect();
                if h.contains('r') { tail.sort_by_key(|&i| rs[i]); rp = vec![0, 1]; rp.extend(tail); }
                if h.contains('C') { cp[2..].reverse(); }
            }
            let sv: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| s0[rp[i]][cp[j]]).collect()).collect();
            let s = &sv;
            let mbar: Vec<usize> = (0..m).collect();
            let qb = qdata("Z36", &mbar, m as i32);
            let rb = run(&make_inst(&qb, s, None));
            println!("stage B: {} d", rb.sols.len());
            for kname in ["Z36", "Z9x|Z4"] {
                let qc = qdata(kname, &vec![0, 3, 6], m as i32);
                for (di, sol) in rb.sols.iter().enumerate().take(std::env::var("TAKE").map(|x| x.parse().unwrap()).unwrap_or(6)) {
                    let d: Vec<Vec<i64>> = (0..r).map(|i| (0..r).map(|j| (sol[i + 2][j + 2][0] - sol[i + 2][j + 2][1]) as i64).collect()).collect();
                    let pt = ptot_of(s, &d);
                    let t0 = std::time::Instant::now();
                    let mut ins = make_inst(&qc, s, Some(&pt));
                    if let Ok(nl) = std::env::var("NODELIMIT") { ins.node_limit = nl.parse().unwrap(); }
                    let rc = run(&ins);
                    println!("{} d{}: sols={} complete={} nodes={} {:.2}s", kname, di, rc.sols.len(), rc.complete, rc.nodes, t0.elapsed().as_secs_f64());
                    if std::env::var("DIAG").is_ok() { println!("  hist(row pos, col) = {:?}", rc.hist.chunks(r + 2).map(|c| c.iter().sum::<u64>()).collect::<Vec<_>>()); println!("  {:?}", &rc.hist[..]); }
                }
            }
        }
        "rowcount" => {
            // rowcount m kname zwhich bfile line limit
            let m: usize = args[2].parse().unwrap();
            let r = m + 1;
            let z = zsub_for(&args[3], &args[4]);
            let qd = qdata(&args[3], &z, m as i32);
            let bs = read_b(&args[5], r);
            let (s, d) = &bs[args[6].parse::<usize>().unwrap()];
            let pt = ptot_of(s, d);
            let ins = make_inst(&qd, s, Some(&pt));
            let lim: usize = args[7].parse().unwrap();
            for i in 1..r + 2 {
                let t0 = std::time::Instant::now();
                let (l, comp) = rows::row_list(&ins, i, lim);
                println!("row {}: {} rows (complete={}) {:.1}s", i, l.len(), comp, t0.elapsed().as_secs_f64());
            }
        }
        "qinfo" => {
            let z = zsub_for(&args[2], &args[3]);
            let qd = qdata(&args[2], &z, 9);
            let ab = (0..qd.g.ord).all(|a| (0..qd.g.ord).all(|b| qd.g.mul[a][b] == qd.g.mul[b][a]));
            println!("K={} Z={:?} |Q|={} abelian={} in_t={:?}", args[2], z, qd.g.ord, ab, qd.in_t);
        }
        _ => panic!("unknown command"),
    }
}
