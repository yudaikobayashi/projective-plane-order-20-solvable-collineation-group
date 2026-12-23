// Row-based stage C: enumerate, for each row i, all rows satisfying the row's own equations
// ((P)(i,i), (P)(0,i), row sum, coset totals), then backtrack over rows with exact (P)(k,i).
use crate::engine::{gen_cands, Inst, QData, V};

pub fn row_list(ins: &Inst, i: usize, limit: usize) -> (Vec<Vec<V>>, bool) {
    let qd: &QData = ins.qd;
    let r = ins.r;
    let q = qd.g.ord;
    let m = qd.m;
    let z = qd.z;
    let cands: Vec<Vec<V>> = (0..r).map(|j| if j == 0 { vec![] } else { ins.tot[i][j].iter().flat_map(|&(p, qq)| gen_cands(qd, p, qq)).collect() }).collect();
    let ei0 = qd.coset(ins.eps[i], qd.z);
    let e00 = vec![qd.z; q];
    // targets minus j=0 constants
    let c_ii: V = qd.sp(&ei0, &ei0).iter().map(|x| x / m).collect();
    let c_0i: V = qd.sp(&e00, &ei0).iter().map(|x| x / m).collect();
    let t_ii: V = (0..q).map(|x| qd.lam(i, i)[x] - c_ii[x]).collect();
    let t_0i: V = (0..q).map(|x| qd.lam(0, i)[x] - c_0i[x]).collect();
    let e0: Vec<V> = (0..r).map(|j| if j >= 2 { qd.coset(ins.phi[j], qd.z) } else { vec![0; q] }).collect();
    // per cell contributions and suffix min/max
    let contrib = |j: usize, v: &V| -> Vec<i32> {
        let a = qd.sp(v, v);
        let b = qd.sp(&e0[j], v);
        let mut o = Vec::with_capacity(3 * q);
        o.extend(a);
        o.extend(b);
        for x in 0..q { o.push(if j >= 2 { v[x] } else { 0 }); }
        o
    };
    let nk = 3 * q;
    let mut tgt: Vec<i32> = Vec::new();
    tgt.extend(t_ii.iter());
    tgt.extend(t_0i.iter());
    for _ in 0..q { tgt.push(z); }
    let cc: Vec<Vec<Vec<i32>>> = (0..r).map(|j| cands[j].iter().map(|v| contrib(j, v)).collect()).collect();
    let mut smin = vec![vec![0i32; nk]; r + 1];
    let mut smax = vec![vec![0i32; nk]; r + 1];
    for j in (1..r).rev() {
        for k in 0..nk {
            let mn = cc[j].iter().map(|c| c[k]).min().unwrap_or(0);
            let mx = cc[j].iter().map(|c| c[k]).max().unwrap_or(0);
            smin[j][k] = smin[j + 1][k] + mn;
            smax[j][k] = smax[j + 1][k] + mx;
        }
    }
    let mut out: Vec<Vec<V>> = Vec::new();
    let mut cur: Vec<V> = vec![vec![0; q]; r];
    let mut part = vec![0i32; nk];
    let mut full = false;
    fn go(j: usize, r: usize, nk: usize, cands: &Vec<Vec<V>>, cc: &Vec<Vec<Vec<i32>>>, smin: &Vec<Vec<i32>>, smax: &Vec<Vec<i32>>, tgt: &Vec<i32>,
          part: &mut Vec<i32>, cur: &mut Vec<V>, out: &mut Vec<Vec<V>>, limit: usize, full: &mut bool) {
        if *full { return; }
        if j == r {
            if part == tgt { out.push(cur.clone()); if out.len() >= limit { *full = true; } }
            return;
        }
        for (ci, c) in cc[j].iter().enumerate() {
            let mut ok = true;
            for k in 0..nk {
                let p = part[k] + c[k];
                if p + smin[j + 1][k] > tgt[k] || p + smax[j + 1][k] < tgt[k] { ok = false; break; }
            }
            if !ok { continue; }
            for k in 0..nk { part[k] += c[k]; }
            cur[j] = cands[j][ci].clone();
            go(j + 1, r, nk, cands, cc, smin, smax, tgt, part, cur, out, limit, full);
            for k in 0..nk { part[k] -= c[k]; }
        }
    }
    go(1, r, nk, &cands, &cc, &smin, &smax, &tgt, &mut part, &mut cur, &mut out, limit, &mut full);
    for row in out.iter_mut() { row[0] = ei0.clone(); }
    (out, !full)
}

use crate::engine::{check_all, sym_perms, Res};

const SENT: u64 = 1 << 60;

fn pack(v: &[i32]) -> u64 {
    let mut o = 0u64;
    for (x, &c) in v.iter().enumerate() {
        assert!(c >= 0 && c < 1024);
        o |= (c as u64) << (10 * x);
    }
    o
}

struct RS<'a, 'b> {
    ins: &'b Inst<'a>,
    q: usize,
    r: usize,
    cands: Vec<Vec<Vec<V>>>,        // [k][j] candidate values of cell (k,j)
    tgt: Vec<Vec<u64>>,             // packed lam(i,k) - j=0 constant
    lists: Vec<Vec<Vec<u8>>>,       // per row: candidate index per column 1..r-1
    chosen: Vec<Option<usize>>,     // index into lists[i]
    colsum: Vec<Vec<i32>>,
    lacc: Vec<Vec<Vec<i32>>>,       // (L)(j,l) partial over chosen rows (plus row 0)
    res: Res,
    stop: bool,
}

pub fn search_rows(ins: &Inst) -> Res {
    let qd = ins.qd;
    let q = qd.g.ord;
    let r = ins.r;
    let m = qd.m;
    let res = Res { sols: Vec::new(), nodes: 0, complete: true, hist: vec![0; r + 2], right_entries: 0 };
    let cands: Vec<Vec<Vec<V>>> = (0..r).map(|k| (0..r).map(|j| if j == 0 || k == 0 { vec![] } else { ins.tot[k][j].iter().flat_map(|&(p, qq)| gen_cands(qd, p, qq)).collect() }).collect()).collect();
    let mut lists: Vec<Vec<Vec<u8>>> = vec![Vec::new(); r];
    for i in 2..r {
        let (l, comp) = row_list(ins, i, usize::MAX);
        assert!(comp);
        if l.is_empty() {
            return res;
        }
        lists[i] = l.iter().map(|row| (1..r).map(|j| cands[i][j].iter().position(|c| c == &row[j]).unwrap() as u8).collect()).collect();
    }
    let e0: Vec<V> = (0..r).map(|i| if i >= 2 { qd.coset(ins.eps[i], qd.z) } else { vec![0; q] }).collect();
    let mut tgt = vec![vec![0u64; r]; r];
    for k in 1..r {
        for i in 1..r {
            let c: V = qd.sp(&e0[k], &e0[i]).iter().map(|x| x / m).collect();
            let l = qd.lam(k, i);
            let t: V = (0..q).map(|x| l[x] - c[x]).collect();
            tgt[k][i] = pack(&t);
        }
    }
    let first = (2..r).min_by_key(|&i| lists[i].len()).unwrap();
    if std::env::var("NOSYM").is_err() {
        let gp = sym_perms(qd);
        let before = lists[first].len();
        let mut keep = Vec::new();
        let val = |row: &Vec<u8>| -> Vec<i32> { let mut o = Vec::new(); for j in 1..r { o.extend(cands[first][j][row[j - 1] as usize].iter()); } o };
        'cand: for row in lists[first].iter() {
            let rv = val(row);
            for g in gp.iter() {
                let mut img = vec![0i32; rv.len()];
                for c in 0..r - 1 {
                    let j = c + 1;
                    let pm = &g[0][if j >= 2 { 0 } else { 1 }];
                    for x in 0..q { img[c * q + pm[x]] = rv[c * q + x]; }
                }
                if img < rv { continue 'cand; }
            }
            keep.push(row.clone());
        }
        lists[first] = keep;
        if std::env::var("PROG").is_ok() { eprintln!("  symmetry: first row {} list {} -> {}", first, before, lists[first].len()); }
    }
    if std::env::var("PROG").is_ok() {
        eprintln!("  row lists: {:?}", (2..r).map(|i| lists[i].len()).collect::<Vec<_>>());
    }
    // (L) initial: row-0 contributions (1/m) E_0j E_0l^*
    let e0r: Vec<V> = (0..r).map(|j| if j >= 2 { qd.coset(ins.phi[j], qd.z) } else { vec![0; q] }).collect();
    let mut lacc = vec![vec![vec![0i32; q]; r]; r];
    for j in 1..r { for l in 1..r {
        lacc[j][l] = qd.ps(&e0r[j], &e0r[l]).iter().map(|x| x / m).collect();
    } }
    let mut rs = RS { ins, q, r, cands, tgt, lists, chosen: vec![None; r], colsum: vec![vec![0; q]; r], lacc, res, stop: false };
    let avail: Vec<Vec<u32>> = (0..r).map(|i| if i >= 2 { (0..rs.lists[i].len() as u32).collect() } else { Vec::new() }).collect();
    dfs(&mut rs, avail, Some(first));
    rs.res
}

fn dfs(rs: &mut RS, avail: Vec<Vec<u32>>, force: Option<usize>) {
    if rs.stop { return; }
    let r = rs.r;
    let q = rs.q;
    let qd = rs.ins.qd;
    let z = qd.z;
    rs.res.nodes += 1;
    let depth = rs.chosen.iter().filter(|c| c.is_some()).count();
    rs.res.hist[depth] += 1;
    if rs.res.nodes % 2000 == 0 && std::env::var("PROG").is_ok() {
        eprintln!("  progress nodes={} per-depth={:?}", rs.res.nodes, &rs.res.hist[..r]);
    }
    if rs.res.nodes > rs.ins.node_limit { rs.stop = true; rs.res.complete = false; return; }
    let rem: Vec<usize> = (2..r).filter(|&i| rs.chosen[i].is_none()).collect();
    if rem.is_empty() {
        finish(rs);
        return;
    }
    let i = match force { Some(f) => f, None => *rem.iter().min_by_key(|&&i| avail[i].len()).unwrap() };
    let mut others: Vec<usize> = rem.iter().cloned().filter(|&k| k != i).collect();
    others.sort_by_key(|&k| avail[k].len());
    for &ci in avail[i].iter() {
        let row: Vec<V> = (1..r).map(|j| rs.cands[i][j][rs.lists[i][ci as usize][j - 1] as usize].clone()).collect(); // row[j-1]
        // column sums and (L) partial bounds
        let mut ok = true;
        'c1: for c in 0..r - 1 {
            for x in 0..q {
                if rs.colsum[c + 1][x] + row[c][x] > z { ok = false; break 'c1; }
            }
        }
        if !ok { continue; }
        let mut ladd: Vec<(usize, usize, V)> = Vec::new();
        'c2: for j in 1..r { for l in j..r {
            let p = qd.ps(&row[j - 1], &row[l - 1]);
            let lam = qd.lam(j, l);
            for x in 0..q { if rs.lacc[j][l][x] + p[x] > lam[x] { ok = false; break 'c2; } }
            ladd.push((j, l, p));
        } }
        if !ok { continue; }
        for c in 0..r - 1 { for x in 0..q { rs.colsum[c + 1][x] += row[c][x]; } }
        for (j, l, p) in &ladd { for x in 0..q { rs.lacc[*j][*l][x] += p[x]; } }
        // forward checking with packed tables
        let mut navail: Vec<Vec<u32>> = vec![Vec::new(); r];
        let mut dead = false;
        let slow = std::env::var("SLOWCHECK").is_ok();
        let mut slowcount = 0u64;
        for &k in others.iter() {
            let tk = rs.tgt[i][k];
            // tables per column
            let tabs: Vec<Vec<u64>> = (1..r).map(|j| {
                rs.cands[k][j].iter().map(|v| {
                    let bad = (0..q).any(|x| rs.colsum[j][x] + v[x] > z);
                    let p = qd.sp(&row[j - 1], v);
                    pack(&p) + if bad { SENT } else { 0 }
                }).collect()
            }).collect();
            let mut nl = Vec::with_capacity(avail[k].len() / 8 + 1);
            for &ck in avail[k].iter() {
                let idx = &rs.lists[k][ck as usize];
                let mut s = 0u64;
                for c in 0..r - 1 { s = s.wrapping_add(tabs[c][idx[c] as usize]); }
                if s == tk { nl.push(ck); }
                if slow && (ck % 97 == 0 || s == tk) {
                    // independent check: full Q-coefficient inner product and column sums
                    let mut acc = vec![0i32; q];
                    let mut cbad = false;
                    for c in 0..r - 1 {
                        let v = &rs.cands[k][c + 1][idx[c] as usize];
                        let p = qd.sp(&row[c], v);
                        for x in 0..q { acc[x] += p[x]; if rs.colsum[c + 1][x] + v[x] > z { cbad = true; } }
                    }
                    let l = qd.lam(i, k);
                    let e0i = qd.coset(rs.ins.eps[i], qd.z);
                    let e0k = qd.coset(rs.ins.eps[k], qd.z);
                    let c0 = qd.sp(&e0i, &e0k);
                    let want: Vec<i32> = (0..q).map(|x| l[x] - c0[x] / qd.m).collect();
                    let okslow = !cbad && acc == want;
                    assert_eq!(okslow, s == tk, "packed check disagrees with direct check");
                    rs.res.right_entries += 0;
                    slowcount += 1;
                }
            }
            if nl.is_empty() { dead = true; break; }
            navail[k] = nl;
        }
        if slow && slowcount > 0 { rs.res.hist[r + 1] += slowcount; }
        if !dead {
            rs.chosen[i] = Some(ci as usize);
            dfs(rs, navail, None);
            rs.chosen[i] = None;
        }
        for (j, l, p) in &ladd { for x in 0..q { rs.lacc[*j][*l][x] -= p[x]; } }
        for c in 0..r - 1 { for x in 0..q { rs.colsum[c + 1][x] -= row[c][x]; } }
        if rs.stop { return; }
    }
}

/// all rows >= 2 chosen: column sums must be exact; then solve row 1 cell by cell
fn finish(rs: &mut RS) {
    let qd = rs.ins.qd;
    let r = rs.r;
    let q = rs.q;
    for j in 1..r { for x in 0..q { if rs.colsum[j][x] != qd.z { return; } } }
    let mut e = vec![vec![vec![0i32; q]; r]; r];
    e[0][0] = vec![qd.z; q];
    for j in 2..r {
        e[0][j] = qd.coset(rs.ins.phi[j], qd.z);
        e[j][0] = qd.coset(rs.ins.eps[j], qd.z);
    }
    for i in 2..r {
        let ci = rs.chosen[i].unwrap();
        for j in 1..r { e[i][j] = rs.cands[i][j][rs.lists[i][ci][j - 1] as usize].clone(); }
    }
    let cands1: Vec<Vec<V>> = (0..r).map(|j| if j == 0 { vec![] } else { rs.cands[1][j].clone() }).collect();
    rs.res.right_entries += 1; // count of complete rows-2.. configurations
    fn go(j: usize, r: usize, qd: &QData, e: &mut Vec<Vec<V>>, cands: &Vec<Vec<V>>, sols: &mut Vec<Vec<Vec<V>>>) {
        if j == r {
            if check_all(qd, e).is_empty() { sols.push(e.clone()); }
            return;
        }
        for v in cands[j].iter() {
            e[1][j] = v.clone();
            let mut acc = vec![0i32; qd.g.ord];
            for i in 0..r {
                let p = qd.ps(&e[i][j], &e[i][j]);
                let w = if i == 0 { qd.m } else { 1 };
                for x in 0..qd.g.ord { acc[x] += p[x] / w; }
            }
            if acc != qd.lam(j, j) { continue; }
            go(j + 1, r, qd, e, cands, sols);
        }
        e[1][j] = vec![0; qd.g.ord];
    }
    let mut sols = Vec::new();
    go(1, r, qd, &mut e, &cands1, &mut sols);
    for s in sols {
        rs.res.sols.push(s);
        if rs.res.sols.len() >= rs.ins.max_sols { rs.stop = true; rs.res.complete = false; return; }
    }
}
