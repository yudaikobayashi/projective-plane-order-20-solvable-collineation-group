// Group-ring search at level Q = K/Z (Z normal in K, Z <= Mbar).
// Indices 0..R (R = m+3): 0 = Fano orbit (X0 / Y0), 1 = O1 / lines through P1,P2 (regular),
// 2..R-1 = regular orbits on script-M lines / through script-R points.
// E_ij in Z[Q] = image of {g in K : g x_i in L_j}.
// Equations (LOG section 3):
//  (P) sum_j (1/s_j) E_ij^* E_kj = Lam_ik,   (L) sum_i (1/r_i) E_ij E_il^* = Lam_jl,
//  r_0 = s_0 = m, others 1;  linear: sum_{j>=2} E_ij = z Q (each i), sum_{i>=2} E_ij = z Q (each j);
//  coset totals of E_ij on T and on uT fixed by the P1/P2 (m1/m2) conditions.
use crate::grp::Grp;
use crate::irr::{irreps, herm_inv_ridge, Irrep, C};
const EPS: f64 = 1e-6;

pub type V = Vec<i32>;

pub struct QData {
    pub g: Grp,
    pub z: i32,       // |Z|
    pub in_t: Vec<bool>,
    pub n: i32,
    pub m: i32,
}

impl QData {
    pub fn star(&self, a: &V) -> V {
        let mut o = vec![0; self.g.ord];
        for x in 0..self.g.ord {
            o[self.g.inv[x]] = a[x];
        }
        o
    }
    /// a^* b
    pub fn sp(&self, a: &V, b: &V) -> V {
        let q = self.g.ord;
        let mut o = vec![0; q];
        for x in 0..q {
            if a[x] == 0 {
                continue;
            }
            let xi = self.g.inv[x];
            for y in 0..q {
                if b[y] != 0 {
                    o[self.g.mul[xi][y]] += a[x] * b[y];
                }
            }
        }
        o
    }
    /// a b^*
    pub fn ps(&self, a: &V, b: &V) -> V {
        let q = self.g.ord;
        let mut o = vec![0; q];
        for x in 0..q {
            if a[x] == 0 {
                continue;
            }
            for y in 0..q {
                if b[y] != 0 {
                    o[self.g.mul[x][self.g.inv[y]]] += a[x] * b[y];
                }
            }
        }
        o
    }
    /// Lambda_{ab} (same formula for points and lines)
    pub fn lam(&self, a: usize, b: usize) -> V {
        let q = self.g.ord;
        let (n, z) = (self.n, self.z);
        let mut o = vec![0; q];
        for w in 0..q {
            let t = self.in_t[w];
            o[w] = if a >= 2 && b >= 2 {
                if w == 0 { (if a == b { n } else { 0 }) + 2 * (z - 1) } else { 2 * z }
            } else if a >= 2 || b >= 2 {
                2 * z
            } else if a == 0 && b == 0 {
                if t { n * z } else { 2 * z }
            } else if a == 1 && b == 1 {
                if w == 0 { n } else if t { 0 } else { 2 * z }
            } else {
                if t { 0 } else { 2 * z }
            };
        }
        o
    }
    /// coset vector: z on T (sign +1) or on uT (sign -1), zero for 0
    pub fn coset(&self, sign: i32, mult: i32) -> V {
        (0..self.g.ord)
            .map(|w| match sign {
                1 => if self.in_t[w] { mult } else { 0 },
                -1 => if !self.in_t[w] { mult } else { 0 },
                _ => 0,
            })
            .collect()
    }
}

/// Full check of all equations for a complete matrix e[i][j] (i,j in 0..R).
/// Returns list of violated equations (empty = all hold).
pub fn check_all(qd: &QData, e: &Vec<Vec<V>>) -> Vec<String> {
    let r = e.len();
    let q = qd.g.ord;
    let m = qd.m;
    let mut bad = Vec::new();
    let w = |i: usize| if i == 0 { m } else { 1 };
    for i in 0..r {
        for k in 0..r {
            let mut acc = vec![0i32; q];
            for j in 0..r {
                let p = qd.sp(&e[i][j], &e[k][j]);
                for x in 0..q {
                    if p[x] % w(j) != 0 {
                        bad.push(format!("P({},{}) j={} not divisible", i, k, j));
                    }
                    acc[x] += p[x] / w(j);
                }
            }
            if acc != qd.lam(i, k) {
                bad.push(format!("P({},{}) = {:?} want {:?}", i, k, acc, qd.lam(i, k)));
            }
        }
    }
    for j in 0..r {
        for l in 0..r {
            let mut acc = vec![0i32; q];
            for i in 0..r {
                let p = qd.ps(&e[i][j], &e[i][l]);
                for x in 0..q {
                    if p[x] % w(i) != 0 {
                        bad.push(format!("L({},{}) i={} not divisible", j, l, i));
                    }
                    acc[x] += p[x] / w(i);
                }
            }
            if acc != qd.lam(j, l) {
                bad.push(format!("L({},{}) = {:?} want {:?}", j, l, acc, qd.lam(j, l)));
            }
        }
    }
    let full = vec![qd.z; q];
    for i in 0..r {
        let mut s = vec![0; q];
        for j in 2..r {
            for x in 0..q {
                s[x] += e[i][j][x];
            }
        }
        if s != full {
            bad.push(format!("rowsum {}", i));
        }
        let mut s = vec![0; q];
        for k in 2..r {
            for x in 0..q {
                s[x] += e[k][i][x];
            }
        }
        if s != full {
            bad.push(format!("colsum {}", i));
        }
    }
    // P1/P2 and m1/m2 conditions
    for i in 0..r {
        for sign in [1, -1] {
            let c = qd.coset(sign, 1);
            let a0: i32 = (0..q).map(|x| e[i][0][x] * c[x]).sum();
            let a1: i32 = (0..q).map(|x| e[i][1][x] * c[x]).sum();
            if a0 % m != 0 || a0 / m + a1 != 1 {
                bad.push(format!("P-side row {} sign {}", i, sign));
            }
            let b0: i32 = (0..q).map(|x| e[0][i][x] * c[x]).sum();
            let b1: i32 = (0..q).map(|x| e[1][i][x] * c[x]).sum();
            if b0 % m != 0 || b0 / m + b1 != 1 {
                bad.push(format!("m-side col {} sign {}", i, sign));
            }
        }
    }
    bad
}

/// Search instance.
pub struct Inst<'a> {
    pub qd: &'a QData,
    pub r: usize,
    pub eps: Vec<i32>, // eps[i] for i>=2 (0 for i<2)
    pub phi: Vec<i32>,
    /// allowed coset totals (p on T, q on uT) for each regular cell (i,j), i,j>=1
    pub tot: Vec<Vec<Vec<(i32, i32)>>>,
    pub max_sols: usize,
    pub node_limit: u64,
}

pub struct Res {
    pub sols: Vec<Vec<Vec<V>>>,
    pub nodes: u64,
    pub complete: bool,
    pub hist: Vec<u64>,
    pub right_entries: u64,
}

struct St<'a, 'b> {
    ins: &'b Inst<'a>,
    e: Vec<Vec<V>>,
    order: Vec<usize>, // row processing order
    cands: Vec<Vec<Vec<V>>>, // cands[i][j]
    lamp: Vec<Vec<V>>,
    laml: Vec<Vec<V>>,
    pacc: Vec<Vec<V>>, // pacc[i][k] accumulators for (P)
    lacc: Vec<Vec<V>>, // lacc[j][l]
    colsum: Vec<V>,
    rowsum: V,
    res: Res,
    stop: bool,
    irr: Vec<Irrep>,
    rowsuf: Vec<Vec<Vec<f64>>>, // rowsuf[k][ir][j] = sum_{j' > j} ||rho(E_kj')||^2
    trp: Vec<Vec<f64>>,          // trp[ir][i] = Re tr rho(Lam_ii)
    // lookahead tables
    rs_nmin: Vec<Vec<Vec<f64>>>, rs_nmax: Vec<Vec<Vec<f64>>>, // [ir][i][j] = sum_{j'>j} min/max ||rho||^2 over cands of (i,j')
    rs_cmin: Vec<Vec<V>>, rs_cmax: Vec<Vec<V>>,               // [i][j] coefficientwise sum_{j'>j, j'>=2} min/max v(x)
    rs_smin: Vec<Vec<V>>, rs_smax: Vec<Vec<V>>,               // [i][j] sum_{j'>j} min/max (v^* v)(w)
    cs_nmin: Vec<Vec<Vec<f64>>>, cs_nmax: Vec<Vec<Vec<f64>>>, // [ir][ri][j] = sum over rows at positions > ri
    cs_cmin: Vec<Vec<V>>, cs_cmax: Vec<Vec<V>>,               // [ri][j] over later rows with i>=2
    cs_smin: Vec<Vec<V>>, cs_smax: Vec<Vec<V>>,               // [ri][j] (v v^*)(w)
    // symmetry (lex-leader)
    gperm: Vec<[[Vec<usize>; 2]; 2]>, // [g][rowtype][coltype] permutation of Q
    active: Vec<Vec<u16>>,             // per depth
    bes: Vec<Vec<Vec<Vec<C>>>>,        // bes[i][ir][j] = (G_j + lam I)^-1 for suffix j' > j over processed rows
    mitm_on: bool,
    mitm: Vec<Option<Mitm>>,
}

pub struct Mitm {
    pub h: usize,
    cells: Vec<usize>,
    asg: Vec<Vec<u8>>,
    map: std::collections::HashMap<Vec<i32>, Vec<u32>>,
    consts: Vec<V>, // j=0 constants for comps k.., ii, (rowsum: 0), p0
}

pub fn gen_cands(qd: &QData, p: i32, qq: i32) -> Vec<V> {
    let q = qd.g.ord;
    let mut out = Vec::new();
    let mut cur = vec![0; q];
    fn go(qd: &QData, x: usize, rp: i32, rq: i32, cur: &mut V, out: &mut Vec<V>) {
        if x == qd.g.ord {
            if rp == 0 && rq == 0 {
                out.push(cur.clone());
            }
            return;
        }
        let rem = if qd.in_t[x] { rp } else { rq };
        for v in 0..=rem.min(qd.z) {
            cur[x] = v;
            if qd.in_t[x] {
                go(qd, x + 1, rp - v, rq, cur, out);
            } else {
                go(qd, x + 1, rp, rq - v, cur, out);
            }
        }
        cur[x] = 0;
    }
    let _ = q;
    go(qd, 0, p, qq, &mut cur, &mut out);
    out
}

pub fn search(ins: &Inst) -> Res {
    let qd = ins.qd;
    let r = ins.r;
    let q = qd.g.ord;
    let m = qd.m;
    let zero = vec![0i32; q];
    let mut e = vec![vec![zero.clone(); r]; r];
    e[0][0] = vec![qd.z; q];
    for j in 2..r {
        e[0][j] = qd.coset(ins.phi[j], qd.z);
        e[j][0] = qd.coset(ins.eps[j], qd.z);
    }
    let mut cands = vec![vec![Vec::new(); r]; r];
    for i in 1..r {
        for j in 1..r {
            let mut cs = Vec::new();
            for &(p, qq) in &ins.tot[i][j] {
                cs.extend(gen_cands(qd, p, qq));
            }
            cands[i][j] = cs;
        }
    }
    let lamp: Vec<Vec<V>> = (0..r).map(|i| (0..r).map(|k| qd.lam(i, k)).collect()).collect();
    let laml = lamp.clone();
    // (L) accumulators start with row-0 contributions (1/m) E_0j E_0l^*
    let mut lacc = vec![vec![zero.clone(); r]; r];
    for j in 0..r {
        for l in 0..r {
            let p = qd.ps(&e[0][j], &e[0][l]);
            lacc[j][l] = p.iter().map(|x| x / m).collect();
        }
    }
    let mut order: Vec<usize> = (2..r).collect();
    if std::env::var("ROW1FIRST").is_ok() { order.insert(0, 1); } else { order.push(1); }
    let mut st = St {
        ins,
        e,
        order,
        cands,
        lamp,
        laml,
        pacc: vec![vec![zero.clone(); r]; r],
        lacc,
        colsum: vec![zero.clone(); r],
        rowsum: zero.clone(),
        res: Res { sols: Vec::new(), nodes: 0, complete: true, hist: vec![0; r * r + 2], right_entries: 0 },
        stop: false,
        irr: if std::env::var("NOIRR").is_ok() { Vec::new() } else { irreps(qd) },
        rowsuf: vec![Vec::new(); r],
        trp: Vec::new(),
        rs_nmin: vec![], rs_nmax: vec![], rs_cmin: vec![], rs_cmax: vec![], rs_smin: vec![], rs_smax: vec![],
        cs_nmin: vec![], cs_nmax: vec![], cs_cmin: vec![], cs_cmax: vec![], cs_smin: vec![], cs_smax: vec![],
        gperm: vec![],
        active: vec![],
        bes: vec![Vec::new(); r],
        mitm_on: std::env::var("NOMITM").is_err(),
        mitm: (0..r).map(|_| None).collect(),
    };
    st.trp = st.irr.iter().map(|ir| (0..r).map(|i| ir.tr(&st.lamp[i][i])).collect()).collect();
    build_look(&mut st);
    build_sym(&mut st);
    let g0: Vec<u16> = (0..st.gperm.len() as u16).collect();
    st.active = vec![Vec::new(); r * r + 2];
    st.active[1] = g0;
    rec(&mut st, 0, 1);
    st.res
}

fn build_look(st: &mut St) {
    let qd = st.ins.qd;
    let r = st.ins.r;
    let q = qd.g.ord;
    let nir = st.irr.len();
    let big = 1 << 20;
    // per-cell min/max
    let mut nmin = vec![vec![vec![0.0f64; r]; r]; nir];
    let mut nmax = nmin.clone();
    let mut cmin = vec![vec![vec![0i32; q]; r]; r];
    let mut cmax = cmin.clone();
    let mut smin = cmin.clone();
    let mut smax = cmin.clone();
    let mut tmin = cmin.clone(); // (v v^*)
    let mut tmax = cmin.clone();
    for i in 1..r {
        for j in 1..r {
            let cs = &st.cands[i][j];
            for ii in 0..nir {
                let ns: Vec<f64> = cs.iter().map(|v| st.irr[ii].fro2(&st.irr[ii].rho(v))).collect();
                nmin[ii][i][j] = ns.iter().cloned().fold(f64::INFINITY, f64::min);
                nmax[ii][i][j] = ns.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            }
            for x in 0..q {
                cmin[i][j][x] = big; cmax[i][j][x] = -big;
                smin[i][j][x] = big; smax[i][j][x] = -big;
                tmin[i][j][x] = big; tmax[i][j][x] = -big;
            }
            for v in cs {
                let a = qd.sp(v, v);
                let b = qd.ps(v, v);
                for x in 0..q {
                    cmin[i][j][x] = cmin[i][j][x].min(v[x]); cmax[i][j][x] = cmax[i][j][x].max(v[x]);
                    smin[i][j][x] = smin[i][j][x].min(a[x]); smax[i][j][x] = smax[i][j][x].max(a[x]);
                    tmin[i][j][x] = tmin[i][j][x].min(b[x]); tmax[i][j][x] = tmax[i][j][x].max(b[x]);
                }
            }
        }
    }
    // row suffixes: index j means sum over j' in (j, r)
    let zv = vec![0i32; q];
    st.rs_nmin = vec![vec![vec![0.0; r + 1]; r]; nir];
    st.rs_nmax = st.rs_nmin.clone();
    st.rs_cmin = vec![vec![zv.clone(); r + 1]; r];
    st.rs_cmax = st.rs_cmin.clone();
    st.rs_smin = st.rs_cmin.clone();
    st.rs_smax = st.rs_cmin.clone();
    for i in 1..r {
        for j in (1..r).rev() {
            // value at j-1 = value at j + cell j
            for ii in 0..nir {
                st.rs_nmin[ii][i][j - 1] = st.rs_nmin[ii][i][j] + nmin[ii][i][j];
                st.rs_nmax[ii][i][j - 1] = st.rs_nmax[ii][i][j] + nmax[ii][i][j];
            }
            for x in 0..q {
                let (a, b) = if j >= 2 { (cmin[i][j][x], cmax[i][j][x]) } else { (0, 0) };
                st.rs_cmin[i][j - 1][x] = st.rs_cmin[i][j][x] + a;
                st.rs_cmax[i][j - 1][x] = st.rs_cmax[i][j][x] + b;
                st.rs_smin[i][j - 1][x] = st.rs_smin[i][j][x] + smin[i][j][x];
                st.rs_smax[i][j - 1][x] = st.rs_smax[i][j][x] + smax[i][j][x];
            }
        }
    }
    // column suffixes over row positions
    let nr = st.order.len();
    st.cs_nmin = vec![vec![vec![0.0; r]; nr + 1]; nir];
    st.cs_nmax = st.cs_nmin.clone();
    st.cs_cmin = vec![vec![zv.clone(); r]; nr + 1];
    st.cs_cmax = st.cs_cmin.clone();
    st.cs_smin = st.cs_cmin.clone();
    st.cs_smax = st.cs_cmin.clone();
    for pos in (0..nr).rev() {
        let i = st.order[pos];
        for j in 1..r {
            for ii in 0..nir {
                st.cs_nmin[ii][pos][j] = st.cs_nmin[ii][pos + 1][j] + nmin[ii][i][j];
                st.cs_nmax[ii][pos][j] = st.cs_nmax[ii][pos + 1][j] + nmax[ii][i][j];
            }
            for x in 0..q {
                let (a, b) = if i >= 2 { (cmin[i][j][x], cmax[i][j][x]) } else { (0, 0) };
                st.cs_cmin[pos][j][x] = st.cs_cmin[pos + 1][j][x] + a;
                st.cs_cmax[pos][j][x] = st.cs_cmax[pos + 1][j][x] + b;
                st.cs_smin[pos][j][x] = st.cs_smin[pos + 1][j][x] + tmin[i][j][x];
                st.cs_smax[pos][j][x] = st.cs_smax[pos + 1][j][x] + tmax[i][j][x];
            }
        }
    }
    // note: cs_*[pos] includes the row at position pos; "later rows" for row at ri is cs_*[ri+1]
}

fn build_sym(st: &mut St) {
    st.gperm = sym_perms(st.ins.qd);
}

/// apply symmetry g to a full matrix (rows/cols 0 are invariant by construction; applied anyway via alpha only)
pub fn apply_sym(qd: &QData, gp: &[[Vec<usize>; 2]; 2], e: &Vec<Vec<V>>) -> Vec<Vec<V>> {
    let r = e.len();
    let q = qd.g.ord;
    let mut o = e.clone();
    for i in 1..r {
        for j in 1..r {
            let pm = &gp[if i >= 2 { 0 } else { 1 }][if j >= 2 { 0 } else { 1 }];
            let mut img = vec![0; q];
            for x in 0..q { img[pm[x]] = e[i][j][x]; }
            o[i][j] = img;
        }
    }
    o
}

pub fn sym_perms(qd: &QData) -> Vec<[[Vec<usize>; 2]; 2]> {
    let q = qd.g.ord;
    let g = &qd.g;
    let tset: Vec<usize> = (0..q).filter(|&x| qd.in_t[x]).collect();
    if std::env::var("NOSYM").is_ok() || tset.len() <= 1 {
        let id: Vec<usize> = (0..q).collect();
        return vec![[[id.clone(), id.clone()], [id.clone(), id.clone()]]];
    }
    // automorphisms of Q preserving T (brute force over permutations fixing 0)
    let mut auts: Vec<Vec<usize>> = Vec::new();
    let mut perm: Vec<usize> = (0..q).collect();
    fn heap(k: usize, a: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if k == 1 { out.push(a.clone()); return; }
        heap(k - 1, a, out);
        for i in 0..k - 1 {
            if k % 2 == 0 { a.swap(i, k - 1); } else { a.swap(0, k - 1); }
            heap(k - 1, a, out);
        }
    }
    let mut all = Vec::new();
    heap(q, &mut perm, &mut all);
    for p in all {
        if p[0] != 0 { continue; }
        let ok = (0..q).all(|a| (0..q).all(|b| p[g.mul[a][b]] == g.mul[p[a]][p[b]])) && (0..q).all(|a| qd.in_t[a] == qd.in_t[p[a]]);
        if ok { auts.push(p); }
    }
    let mut gp = Vec::new();
    for al in &auts {
        for &c1 in &tset { for &c2 in &tset { for &c3 in &tset { for &c4 in &tset {
            let mk = |a: usize, b: usize| -> Vec<usize> { (0..q).map(|x| g.mul[g.mul[a][al[x]]][b]).collect() };
            // rowtype 0: rows >= 2 (right factor c1^-1), rowtype 1: row 1 (c3^-1); coltype 0: cols >= 2 (left c2), 1: col 1 (c4)
            gp.push([[mk(c2, g.inv[c1]), mk(c4, g.inv[c1])], [mk(c2, g.inv[c3]), mk(c4, g.inv[c3])]]);
        } } } }
    }
    gp
}

fn le(a: &V, b: &V) -> bool {
    a.iter().zip(b.iter()).all(|(x, y)| x <= y)
}

fn rec(st: &mut St, ri: usize, j: usize) {
    if st.stop {
        return;
    }
    let r = st.ins.r;
    let qd = st.ins.qd;
    let q = qd.g.ord;
    let m = qd.m;
    if ri == st.order.len() {
        // full check
        let bad = check_all(qd, &st.e);
        if bad.is_empty() {
            st.res.sols.push(st.e.clone());
            if st.res.sols.len() >= st.ins.max_sols {
                st.stop = true;
                st.res.complete = false;
            }
        } else {
            panic!("search produced invalid matrix: {:?}", &bad[..bad.len().min(3)]);
        }
        return;
    }
    let i = st.order[ri];
    if j == r {
        // row i complete: exact checks of (P)(k,i) for processed rows k and (P)(i,i), (P)(0,i), row sum
        let done: Vec<usize> = st.order[..ri].to_vec();
        for &k in done.iter().chain(std::iter::once(&i)) {
            if st.pacc[i][k] != st.lamp[k][i] {
                return;
            }
        }
        // (P)(0,i): sum_j w_j E_0j^* E_ij
        let mut acc = vec![0i32; q];
        for jj in 0..r {
            let p = qd.sp(&st.e[0][jj], &st.e[i][jj]);
            let wj = if jj == 0 { m } else { 1 };
            for x in 0..q {
                acc[x] += p[x] / wj;
            }
        }
        if acc != st.lamp[0][i] {
            return;
        }
        if i >= 2 || i == 1 {
            if st.rowsum.iter().any(|&x| x != qd.z) {
                return;
            }
        }
        let mut suf = Vec::new();
        for ir in &st.irr {
            let mut v = vec![0.0f64; r + 1];
            for jj in (1..r).rev() {
                v[jj - 1] = v[jj] + ir.fro2(&ir.rho(&st.e[i][jj]));
            }
            // v[j] = sum_{j' > j}
            suf.push(v);
        }
        st.rowsuf[i] = suf;
        st.res.hist[(ri + 1) * r] += 1; // row completions stored at j = 0 slot of next row
        let a = st.active[ri * r + r].clone();
        st.active[(ri + 1) * r + 1] = a;
        let saved_rowsum = std::mem::replace(&mut st.rowsum, vec![0; q]);
        rec(st, ri + 1, 1);
        st.rowsum = saved_rowsum;
        return;
    }
    st.res.nodes += 1;
    st.res.hist[ri * r + j] += 1;
    if st.res.nodes % 2000000 == 0 && std::env::var("PROG").is_ok() {
        let rc: Vec<u64> = (1..r).map(|k| st.res.hist[k * r]).collect();
        eprintln!("  progress nodes={} rowcompl={:?} right={}", st.res.nodes, rc, st.res.right_entries);
    }
    if j == 1 && !st.irr.is_empty() && ri > 0 && std::env::var("NOBES").is_err() {
        let done: Vec<usize> = st.order[..ri].to_vec();
        let mut per_ir = Vec::new();
        for ir in st.irr.iter() {
            let d = ir.dim;
            let nd = done.len();
            let dd = d * nd;
            let rk: Vec<Vec<crate::irr::M2>> = done.iter().map(|&k| (0..r).map(|jj| ir.rho(&st.e[k][jj])).collect()).collect();
            let mut g = vec![C(0.0, 0.0); dd * dd];
            let mut invs = vec![Vec::new(); r];
            for jj in (1..r).rev() {
                // invs[jj] = suffix j' > jj ; current g holds suffix j' > jj
                invs[jj] = herm_inv_ridge(&g, dd, 1e-4);
                for a in 0..nd { for s in 0..d { for b in 0..nd { for s2 in 0..d {
                    let mut acc = C(0.0, 0.0);
                    for u in 0..d { acc = acc.addp(rk[a][jj][u][s].conj().mulp(rk[b][jj][u][s2])); }
                    let idx = (a * d + s) * dd + (b * d + s2);
                    g[idx] = g[idx].addp(acc);
                } } } }
            }
            per_ir.push(invs);
        }
        st.bes[i] = per_ir;
    }
    if st.res.nodes > st.ins.node_limit {
        st.stop = true;
        st.res.complete = false;
        return;
    }
    if st.mitm_on && j == 1 {
        build_right(st, ri);
    }
    if st.mitm_on && st.mitm[i].is_some() && j == st.mitm[i].as_ref().unwrap().h + 1 {
        mitm_join(st, ri);
        return;
    }
    let ncand = st.cands[i][j].len();
    for ci in 0..ncand {
        let v = st.cands[i][j][ci].clone();
        if let Some(u) = place(st, ri, j, &v) {
            rec(st, ri, j + 1);
            unplace(st, ri, j, &v, u);
            if st.stop {
                return;
            }
        }
    }
}

type Undo = (Vec<(usize, V)>, Vec<(usize, usize, V)>);

fn unplace(st: &mut St, ri: usize, j: usize, v: &V, u: Undo) {
    let qd = st.ins.qd;
    let q = qd.g.ord;
    let i = st.order[ri];
    let (addp, addl) = u;
    if i >= 2 {
        for x in 0..q {
            st.colsum[j][x] -= v[x];
        }
    }
    if j >= 2 {
        for x in 0..q {
            st.rowsum[x] -= v[x];
        }
    }
    for (a, b, p) in &addl {
        for x in 0..q {
            st.lacc[*a][*b][x] -= p[x];
        }
    }
    for (k, p) in &addp {
        for x in 0..q {
            st.pacc[i][*k][x] -= p[x];
        }
    }
    st.e[i][j] = vec![0; q];
}

/// all checks for placing v at (row position ri, column j); applies and returns undo info if accepted
fn place(st: &mut St, ri: usize, j: usize, v: &V) -> Option<Undo> {
    let r = st.ins.r;
    let qd = st.ins.qd;
    let q = qd.g.ord;
    let m = qd.m;
    let i = st.order[ri];
    let done: Vec<usize> = st.order[..ri].to_vec();
    let v = v.clone();
    // row sum / col sum bounds (j >= 2 for row sum; i >= 2 for col sum)
    if j >= 2 {
        if (0..q).any(|x| st.rowsum[x] + v[x] > qd.z) {
            return None;
        }
    }
    if i >= 2 {
        if (0..q).any(|x| st.colsum[j][x] + v[x] > qd.z) {
            return None;
        }
    }
    // (P) contributions: pacc[i][k] += E_kj^* v  (for processed k), pacc[i][i] += v^* v
    let mut addp: Vec<(usize, V)> = Vec::new();
    let mut ok = true;
    for &k in done.iter() {
        let p = qd.sp(&st.e[k][j], &v);
        let mut nv = st.pacc[i][k].clone();
        for x in 0..q {
            nv[x] += p[x];
        }
        if !le(&nv, &st.lamp[k][i]) {
            ok = false;
            break;
        }
        addp.push((k, p));
    }
    if !ok {
        return None;
    }
    {
        let p = qd.sp(&v, &v);
        let mut nv = st.pacc[i][i].clone();
        // the j = 0 term of (P)(i,i) is a known constant: add it when j == 1
        if j == 1 {
            let p0 = qd.sp(&st.e[i][0], &st.e[i][0]);
            for x in 0..q {
                nv[x] += p0[x] / m;
            }
        }
        for x in 0..q {
            nv[x] += p[x];
        }
        if !le(&nv, &st.lamp[i][i]) {
            return None;
        }
        addp.push((i, nv.iter().zip(st.pacc[i][i].iter()).map(|(a, b)| a - b).collect()));
    }
    // the j=0 terms for (P)(k,i), k processed, are constants: add at j == 1
    if j == 1 {
        let mut ok2 = true;
        for idx in 0..addp.len() - 1 {
            let k = addp[idx].0;
            let p0 = qd.sp(&st.e[k][0], &st.e[i][0]);
            for x in 0..q {
                addp[idx].1[x] += p0[x] / m;
            }
            let nv: V = (0..q).map(|x| st.pacc[i][k][x] + addp[idx].1[x]).collect();
            if !le(&nv, &st.lamp[k][i]) {
                ok2 = false;
                break;
            }
        }
        if !ok2 {
            return None;
        }
    }
    // (L) contributions: lacc[j][l] += v E_il^* for l < j assigned in this row (l = 0 known, 1..j-1), and l = j
    let mut addl: Vec<(usize, usize, V)> = Vec::new();
    let mut ls: Vec<usize> = (0..j).collect();
    ls.push(j);
    for &l in &ls {
        let other = if l == j { v.clone() } else { st.e[i][l].clone() };
        let p = qd.ps(&v, &other);
        let mut nv = st.lacc[j][l].clone();
        for x in 0..q {
            nv[x] += p[x];
        }
        if !le(&nv, &st.laml[j][l]) {
            ok = false;
            break;
        }
        addl.push((j, l, p));
    }
    if !ok {
        return None;
    }
    // representation-theoretic pruning (norms and Cauchy-Schwarz), nontrivial-on-T irreps only
    if !st.irr.is_empty() {
        let pii_delta = &addp.last().unwrap().1;
        let pii_new: V = (0..q).map(|x| st.pacc[i][i][x] + pii_delta[x]).collect();
        let ljj_delta = &addl.last().unwrap().2;
        let ljj_new: V = (0..q).map(|x| st.lacc[j][j][x] + ljj_delta[x]).collect();
        let mut bad = false;
        'irl: for (ii, ir) in st.irr.iter().enumerate() {
            let rem_i = st.trp[ii][i] - ir.tr(&pii_new);
            if rem_i < -EPS { bad = true; break; }
            let nd = addp.len() - 1;
            let mut rm: Vec<crate::irr::M2> = Vec::with_capacity(nd);
            for idx in 0..nd {
                let (k, ref pd) = addp[idx];
                let resid: V = (0..q).map(|x| st.lamp[k][i][x] - st.pacc[i][k][x] - pd[x]).collect();
                let mr = ir.rho(&resid);
                let f = ir.fro2(&mr);
                if f > st.rowsuf[k][ii][j] * rem_i.max(0.0) + EPS { bad = true; break 'irl; }
                rm.push(mr);
            }
            if nd > 1 && !st.bes[i].is_empty() {
                let d = ir.dim;
                let dd = d * nd;
                let ginv = &st.bes[i][ii][j];
                let mut quad = 0.0;
                for t in 0..d {
                    // R_x, x = (a, s): rm[a][s][t]
                    for x in 0..dd {
                        let rx = rm[x / d][x % d][t].conj();
                        let mut acc = C(0.0, 0.0);
                        for y in 0..dd { acc = acc.addp(ginv[x * dd + y].mulp(rm[y / d][y % d][t])); }
                        quad += rx.mulp(acc).0;
                    }
                }
                if quad > rem_i.max(0.0) + 1e-5 * (1.0 + rem_i.abs()) { bad = true; break 'irl; }
            }
            let rem_j = st.trp[ii][j] - ir.tr(&ljj_new);
            if rem_j < -EPS { bad = true; break; }
            let nv = ir.fro2(&ir.rho(&v));
            for l in 1..r {
                if l == j { continue; }
                if l < j {
                    // addl index: ls = [0,1,..,j-1, j] -> l is at position l
                    let resid: V = (0..q).map(|x| st.laml[j][l][x] - st.lacc[j][l][x] - addl[l].2[x]).collect();
                    let rem_l = st.trp[ii][l] - ir.tr(&st.lacc[l][l]);
                    if ir.fro2(&ir.rho(&resid)) > rem_j.max(0.0) * rem_l.max(0.0) + EPS { bad = true; break 'irl; }
                } else {
                    let resid: V = (0..q).map(|x| st.laml[l][j][x] - st.lacc[l][j][x]).collect();
                    let rem_l = st.trp[ii][l] - ir.tr(&st.lacc[l][l]);
                    if ir.fro2(&ir.rho(&resid)) > (nv + rem_j.max(0.0)) * rem_l.max(0.0) + EPS { bad = true; break 'irl; }
                }
            }
        }
        if bad { return None; }
    }
    // lookahead (min/max of remaining cells)
    {
        let pii_new: V = (0..q).map(|x| st.pacc[i][i][x] + addp.last().unwrap().1[x]).collect();
        let ljj_new: V = (0..q).map(|x| st.lacc[j][j][x] + addl.last().unwrap().2[x]).collect();
        let mut bad = false;
        for (ii, ir) in st.irr.iter().enumerate() {
            let a = ir.tr(&pii_new);
            if a + st.rs_nmin[ii][i][j] > st.trp[ii][i] + EPS || a + st.rs_nmax[ii][i][j] < st.trp[ii][i] - EPS { bad = true; break; }
            let b = ir.tr(&ljj_new);
            if b + st.cs_nmin[ii][ri + 1][j] > st.trp[ii][j] + EPS || b + st.cs_nmax[ii][ri + 1][j] < st.trp[ii][j] - EPS { bad = true; break; }
        }
        if bad { return None; }
        let zz = qd.z;
        for x in 0..q {
            let rs = st.rowsum[x] + if j >= 2 { v[x] } else { 0 };
            if rs + st.rs_cmin[i][j][x] > zz || rs + st.rs_cmax[i][j][x] < zz { bad = true; break; }
            if pii_new[x] + st.rs_smin[i][j][x] > st.lamp[i][i][x] || pii_new[x] + st.rs_smax[i][j][x] < st.lamp[i][i][x] { bad = true; break; }
            if i >= 2 {
                let cs = st.colsum[j][x] + v[x];
                if cs + st.cs_cmin[ri + 1][j][x] > zz || cs + st.cs_cmax[ri + 1][j][x] < zz { bad = true; break; }
            }
            if ljj_new[x] + st.cs_smin[ri + 1][j][x] > st.laml[j][j][x] || ljj_new[x] + st.cs_smax[ri + 1][j][x] < st.laml[j][j][x] { bad = true; break; }
        }
        if bad { return None; }
    }
    // lex-leader symmetry breaking
    let dpt = ri * r + j;
    {
        let rt = if i >= 2 { 0 } else { 1 };
        let ct = if j >= 2 { 0 } else { 1 };
        let mut nact: Vec<u16> = Vec::new();
        let mut bad = false;
        let mut img = vec![0i32; q];
        for &gi in st.active[dpt].iter() {
            let pm = &st.gperm[gi as usize][rt][ct];
            for x in 0..q { img[pm[x]] = v[x]; }
            match img.cmp(&v) {
                std::cmp::Ordering::Less => { bad = true; break; }
                std::cmp::Ordering::Equal => nact.push(gi),
                _ => {}
            }
        }
        if bad { return None; }
        st.active[dpt + 1] = nact;
    }
    // apply
    st.e[i][j] = v.clone();
    for (k, p) in &addp {
        for x in 0..q {
            st.pacc[i][*k][x] += p[x];
        }
    }
    for (a, b, p) in &addl {
        for x in 0..q {
            st.lacc[*a][*b][x] += p[x];
        }
    }
    if j >= 2 {
        for x in 0..q {
            st.rowsum[x] += v[x];
        }
    }
    if i >= 2 {
        for x in 0..q {
            st.colsum[j][x] += v[x];
        }
    }
    Some((addp, addl))
}

fn build_right(st: &mut St, ri: usize) {
    let r = st.ins.r;
    let qd = st.ins.qd;
    let q = qd.g.ord;
    let m = qd.m;
    let z = qd.z;
    let i = st.order[ri];
    let done: Vec<usize> = st.order[..ri].to_vec();
    let lim: f64 = std::env::var("MITMLIM").map(|x| x.parse().unwrap()).unwrap_or(300000.0);
    let mut cells: Vec<usize> = Vec::new();
    let mut prod = 1.0f64;
    let mut jj = r - 1;
    while jj >= 2 {
        let c = st.cands[i][jj].len() as f64;
        if prod * c > lim { break; }
        prod *= c;
        cells.insert(0, jj);
        jj -= 1;
    }
    if cells.len() < 2 || cells[0] <= 2 {
        st.mitm[i] = None;
        return;
    }
    let h = cells[0] - 1;
    let nd = done.len();
    let nc = nd + 3; // comps: k in done, ii, rowsum, p0
    // constants
    let mut consts: Vec<V> = Vec::new();
    for &k in &done { consts.push(qd.sp(&st.e[k][0], &st.e[i][0]).iter().map(|x| x / m).collect()); }
    consts.push(qd.sp(&st.e[i][0], &st.e[i][0]).iter().map(|x| x / m).collect());
    consts.push(vec![0; q]);
    consts.push(qd.sp(&st.e[0][0], &st.e[i][0]).iter().map(|x| x / m).collect());
    let mut tgt: Vec<V> = Vec::new();
    for (a, &k) in done.iter().enumerate() { tgt.push((0..q).map(|x| st.lamp[k][i][x] - consts[a][x]).collect()); }
    tgt.push((0..q).map(|x| st.lamp[i][i][x] - consts[nd][x]).collect());
    tgt.push(vec![z; q]);
    tgt.push((0..q).map(|x| st.lamp[0][i][x] - consts[nd + 2][x]).collect());
    // per-cell contribution of candidate v to comps
    let contrib = |st: &St, j: usize, v: &V| -> Vec<V> {
        let mut o: Vec<V> = Vec::with_capacity(nc);
        for &k in &done { o.push(qd.sp(&st.e[k][j], v)); }
        o.push(qd.sp(v, v));
        o.push(if j >= 2 { v.clone() } else { vec![0; q] });
        o.push(qd.sp(&st.e[0][j], v));
        o
    };
    let big = 1 << 28;
    let minmax = |st: &St, j: usize| -> (Vec<V>, Vec<V>) {
        let mut mn = vec![vec![big; q]; nc];
        let mut mx = vec![vec![-big; q]; nc];
        for v in &st.cands[i][j] {
            let c = contrib(st, j, v);
            for a in 0..nc { for x in 0..q { mn[a][x] = mn[a][x].min(c[a][x]); mx[a][x] = mx[a][x].max(c[a][x]); } }
        }
        (mn, mx)
    };
    let mut lmin = vec![vec![0; q]; nc];
    let mut lmax = vec![vec![0; q]; nc];
    for j in 1..=h {
        let (mn, mx) = minmax(st, j);
        for a in 0..nc { for x in 0..q { lmin[a][x] += mn[a][x]; lmax[a][x] += mx[a][x]; } }
    }
    // suffix min/max within right cells
    let nr = cells.len();
    let mut smin = vec![vec![vec![0; q]; nc]; nr + 1];
    let mut smax = vec![vec![vec![0; q]; nc]; nr + 1];
    for t in (0..nr).rev() {
        let (mn, mx) = minmax(st, cells[t]);
        for a in 0..nc { for x in 0..q { smin[t][a][x] = smin[t + 1][a][x] + mn[a][x]; smax[t][a][x] = smax[t + 1][a][x] + mx[a][x]; } }
    }
    // candidate contributions cached
    let cc: Vec<Vec<Vec<V>>> = cells.iter().map(|&j| st.cands[i][j].iter().map(|v| contrib(st, j, v)).collect()).collect();
    // per-cell column feasibility filter (independent of the rest of the row)
    let colok: Vec<Vec<bool>> = cells.iter().map(|&j| {
        st.cands[i][j].iter().map(|v| {
            let vv = qd.ps(v, v);
            for x in 0..q {
                if i >= 2 {
                    let c = st.colsum[j][x] + v[x];
                    if c > z || c + st.cs_cmin[ri + 1][j][x] > z || c + st.cs_cmax[ri + 1][j][x] < z { return false; }
                }
                let l = st.lacc[j][j][x] + vv[x];
                if l > st.laml[j][j][x] || l + st.cs_smin[ri + 1][j][x] > st.laml[j][j][x] || l + st.cs_smax[ri + 1][j][x] < st.laml[j][j][x] { return false; }
            }
            true
        }).collect()
    }).collect();
    let mut asg: Vec<Vec<u8>> = Vec::new();
    let mut map: std::collections::HashMap<Vec<i32>, Vec<u32>> = std::collections::HashMap::new();
    let mut cur: Vec<u8> = vec![0; nr];
    let mut part = vec![vec![0i32; q]; nc];
    fn go(t: usize, nr: usize, nc: usize, q: usize, cc: &Vec<Vec<Vec<V>>>, colok: &Vec<Vec<bool>>, smin: &Vec<Vec<V>>, smax: &Vec<Vec<V>>,
          lmin: &Vec<V>, lmax: &Vec<V>, tgt: &Vec<V>, cur: &mut Vec<u8>, part: &mut Vec<V>, asg: &mut Vec<Vec<u8>>,
          map: &mut std::collections::HashMap<Vec<i32>, Vec<u32>>) {
        if t == nr {
            let mut key = Vec::with_capacity(nc * q);
            for a in 0..nc { for x in 0..q { key.push(tgt[a][x] - part[a][x]); } }
            map.entry(key).or_insert_with(Vec::new).push(asg.len() as u32);
            asg.push(cur.clone());
            return;
        }
        for ci in 0..cc[t].len() {
            if !colok[t][ci] { continue; }
            let c = &cc[t][ci];
            let mut ok = true;
            'chk: for a in 0..nc { for x in 0..q {
                let p = part[a][x] + c[a][x];
                // full row: left + right = tgt ; left in [lmin, lmax]
                if p + smin[t + 1][a][x] > tgt[a][x] - lmin[a][x] || p + smax[t + 1][a][x] < tgt[a][x] - lmax[a][x] { ok = false; break 'chk; }
            } }
            if !ok { continue; }
            for a in 0..nc { for x in 0..q { part[a][x] += c[a][x]; } }
            cur[t] = ci as u8;
            go(t + 1, nr, nc, q, cc, colok, smin, smax, lmin, lmax, tgt, cur, part, asg, map);
            for a in 0..nc { for x in 0..q { part[a][x] -= c[a][x]; } }
        }
    }
    go(0, nr, nc, q, &cc, &colok, &smin, &smax, &lmin, &lmax, &tgt, &mut cur, &mut part, &mut asg, &mut map);
    st.res.right_entries += asg.len() as u64;
    st.mitm[i] = Some(Mitm { h, cells, asg, map, consts });
}

fn mitm_join(st: &mut St, ri: usize) {
    let qd = st.ins.qd;
    let q = qd.g.ord;
    let i = st.order[ri];
    let done: Vec<usize> = st.order[..ri].to_vec();
    let nd = done.len();
    // left comps
    let mut key: Vec<i32> = Vec::new();
    {
        let mt = st.mitm[i].as_ref().unwrap();
        for (a, &k) in done.iter().enumerate() { for x in 0..q { key.push(st.pacc[i][k][x] - mt.consts[a][x]); } }
        for x in 0..q { key.push(st.pacc[i][i][x] - mt.consts[nd][x]); }
        for x in 0..q { key.push(st.rowsum[x]); }
        let mut p0 = vec![0i32; q];
        for j in 1..=mt.h {
            let p = qd.sp(&st.e[0][j], &st.e[i][j]);
            for x in 0..q { p0[x] += p[x]; }
        }
        for x in 0..q { key.push(p0[x]); }
    }
    let list: Vec<Vec<u8>> = match st.mitm[i].as_ref().unwrap().map.get(&key) {
        None => return,
        Some(l) => l.iter().map(|&id| st.mitm[i].as_ref().unwrap().asg[id as usize].clone()).collect(),
    };
    let cells = st.mitm[i].as_ref().unwrap().cells.clone();
    for a in list {
        let mut undos: Vec<(usize, V, Undo)> = Vec::new();
        let mut ok = true;
        for (t, &j) in cells.iter().enumerate() {
            let v = st.cands[i][j][a[t] as usize].clone();
            st.res.nodes += 1;
            match place(st, ri, j, &v) {
                Some(u) => undos.push((j, v, u)),
                None => { ok = false; break; }
            }
        }
        if ok {
            rec(st, ri, st.ins.r);
        }
        while let Some((j, v, u)) = undos.pop() {
            unplace(st, ri, j, &v, u);
        }
        if st.stop { return; }
    }
}
