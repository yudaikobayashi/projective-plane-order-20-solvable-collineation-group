// Engine 2: same equations as engine.rs, but cells are filled in an interleaved order
// (row 2, column 2, row 3, column 3, ..., row 1, column 1) so that both row equations (P) and
// column equations (L) become exact early. Generic bookkeeping per equation:
// accumulator (sum of known terms), number of unknown terms, bounds (all terms are >= 0 coefficientwise),
// lookahead for diagonal equations / row and column sums, Cauchy-Schwarz in irreps nontrivial on T,
// lex-leader symmetry breaking along the cell order. Positives are re-verified by check_all.
use crate::engine::{check_all, gen_cands, sym_perms, Inst, QData, Res, V};
use crate::irr::{irreps, Irrep};

const EPS: f64 = 1e-6;

struct St2<'a, 'b> {
    ins: &'b Inst<'a>,
    r: usize,
    q: usize,
    e: Vec<Vec<V>>,
    known: Vec<Vec<bool>>,
    cands: Vec<Vec<Vec<V>>>,
    order: Vec<(usize, usize)>,
    lam: Vec<Vec<V>>,
    // row eqs P(a,b) a<=b and column eqs L(a,b) a<=b
    pacc: Vec<Vec<V>>,
    prem: Vec<Vec<usize>>,
    lacc: Vec<Vec<V>>,
    lrem: Vec<Vec<usize>>,
    rowsum: Vec<V>,
    colsum: Vec<V>,
    // lookahead sums over unassigned cells: per row i / column j
    r_smin: Vec<V>, r_smax: Vec<V>, // (v^* v) min/max summed over unassigned cells of row i
    c_smin: Vec<V>, c_smax: Vec<V>, // (v v^*) over unassigned cells of column j
    r_cmin: Vec<V>, r_cmax: Vec<V>, // v over unassigned cells of row i with j >= 2
    c_cmin: Vec<V>, c_cmax: Vec<V>, // v over unassigned cells of column j with i >= 2
    r_nmin: Vec<Vec<f64>>, r_nmax: Vec<Vec<f64>>, // [ir][i]
    c_nmin: Vec<Vec<f64>>, c_nmax: Vec<Vec<f64>>,
    // per-cell tables
    cell_smin: Vec<Vec<V>>, cell_smax: Vec<Vec<V>>, cell_tmin: Vec<Vec<V>>, cell_tmax: Vec<Vec<V>>,
    cell_cmin: Vec<Vec<V>>, cell_cmax: Vec<Vec<V>>,
    cell_nmin: Vec<Vec<Vec<f64>>>, cell_nmax: Vec<Vec<Vec<f64>>>,
    // irreps
    irr: Vec<Irrep>,
    norm: Vec<Vec<Vec<f64>>>, // [ir][i][j] norm of assigned cell
    trd: Vec<Vec<f64>>,       // [ir][i] Re tr rho(Lam_ii)
    // symmetry
    gperm: Vec<[[Vec<usize>; 2]; 2]>,
    active: Vec<Vec<u16>>,
    res: Res,
    stop: bool,
}

fn le(a: &V, b: &V) -> bool {
    a.iter().zip(b.iter()).all(|(x, y)| x <= y)
}

pub fn search2(ins: &Inst) -> Res {
    let qd = ins.qd;
    let r = ins.r;
    let q = qd.g.ord;
    let m = qd.m;
    let zero = vec![0i32; q];
    let mut e = vec![vec![zero.clone(); r]; r];
    let mut known = vec![vec![false; r]; r];
    e[0][0] = vec![qd.z; q];
    for j in 0..r {
        known[0][j] = true;
        known[j][0] = true;
    }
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
    // cell order
    let mut order = Vec::new();
    let mut seen = vec![vec![false; r]; r];
    let mut seq: Vec<(bool, usize)> = Vec::new();
    for t in 2..r {
        seq.push((true, t));
        seq.push((false, t));
    }
    seq.push((true, 1));
    seq.push((false, 1));
    if std::env::var("R1FIRST").is_ok() {
        seq = vec![(true, 1), (false, 1)];
        for t in 2..r {
            seq.push((true, t));
            seq.push((false, t));
        }
    }
    if std::env::var("ROWWISE").is_ok() {
        seq = (2..r).map(|t| (true, t)).collect();
        seq.push((true, 1));
    }
    for (isrow, t) in seq {
        for u in 1..r {
            let (i, j) = if isrow { (t, u) } else { (u, t) };
            if !seen[i][j] {
                seen[i][j] = true;
                order.push((i, j));
            }
        }
    }
    assert_eq!(order.len(), (r - 1) * (r - 1));
    let lam: Vec<Vec<V>> = (0..r).map(|a| (0..r).map(|b| qd.lam(a, b)).collect()).collect();
    let irr = if std::env::var("NOIRR").is_ok() { Vec::new() } else { irreps(qd) };
    let nir = irr.len();
    let big = 1 << 28;
    let mut st = St2 {
        ins,
        r,
        q,
        e,
        known,
        cands,
        order,
        lam,
        pacc: vec![vec![zero.clone(); r]; r],
        prem: vec![vec![0; r]; r],
        lacc: vec![vec![zero.clone(); r]; r],
        lrem: vec![vec![0; r]; r],
        rowsum: vec![zero.clone(); r],
        colsum: vec![zero.clone(); r],
        r_smin: vec![zero.clone(); r], r_smax: vec![zero.clone(); r],
        c_smin: vec![zero.clone(); r], c_smax: vec![zero.clone(); r],
        r_cmin: vec![zero.clone(); r], r_cmax: vec![zero.clone(); r],
        c_cmin: vec![zero.clone(); r], c_cmax: vec![zero.clone(); r],
        r_nmin: vec![vec![0.0; r]; nir], r_nmax: vec![vec![0.0; r]; nir],
        c_nmin: vec![vec![0.0; r]; nir], c_nmax: vec![vec![0.0; r]; nir],
        cell_smin: vec![vec![zero.clone(); r]; r], cell_smax: vec![vec![zero.clone(); r]; r],
        cell_tmin: vec![vec![zero.clone(); r]; r], cell_tmax: vec![vec![zero.clone(); r]; r],
        cell_cmin: vec![vec![zero.clone(); r]; r], cell_cmax: vec![vec![zero.clone(); r]; r],
        cell_nmin: vec![vec![vec![0.0; r]; r]; nir], cell_nmax: vec![vec![vec![0.0; r]; r]; nir],
        irr,
        norm: vec![vec![vec![0.0; r]; r]; nir],
        trd: Vec::new(),
        gperm: sym_perms(qd),
        active: Vec::new(),
        res: Res { sols: Vec::new(), nodes: 0, complete: true, hist: vec![0; r * r + 2], right_entries: 0 },
        stop: false,
    };
    st.trd = st.irr.iter().map(|ir| (0..r).map(|a| ir.tr(&st.lam[a][a])).collect()).collect();
    // per-cell tables
    for i in 1..r {
        for j in 1..r {
            let mut smin = vec![big; q];
            let mut smax = vec![-big; q];
            let mut tmin = vec![big; q];
            let mut tmax = vec![-big; q];
            let mut cmin = vec![big; q];
            let mut cmax = vec![-big; q];
            for v in &st.cands[i][j] {
                let a = qd.sp(v, v);
                let b = qd.ps(v, v);
                for x in 0..q {
                    smin[x] = smin[x].min(a[x]); smax[x] = smax[x].max(a[x]);
                    tmin[x] = tmin[x].min(b[x]); tmax[x] = tmax[x].max(b[x]);
                    cmin[x] = cmin[x].min(v[x]); cmax[x] = cmax[x].max(v[x]);
                }
            }
            if st.cands[i][j].is_empty() {
                // no candidate: search is trivially empty
                return st.res;
            }
            for ii in 0..nir {
                let ns: Vec<f64> = st.cands[i][j].iter().map(|v| st.irr[ii].fro2(&st.irr[ii].rho(v))).collect();
                st.cell_nmin[ii][i][j] = ns.iter().cloned().fold(f64::INFINITY, f64::min);
                st.cell_nmax[ii][i][j] = ns.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                st.r_nmin[ii][i] += st.cell_nmin[ii][i][j];
                st.r_nmax[ii][i] += st.cell_nmax[ii][i][j];
                st.c_nmin[ii][j] += st.cell_nmin[ii][i][j];
                st.c_nmax[ii][j] += st.cell_nmax[ii][i][j];
            }
            for x in 0..q {
                st.r_smin[i][x] += smin[x]; st.r_smax[i][x] += smax[x];
                st.c_smin[j][x] += tmin[x]; st.c_smax[j][x] += tmax[x];
                if j >= 2 { st.r_cmin[i][x] += cmin[x]; st.r_cmax[i][x] += cmax[x]; }
                if i >= 2 { st.c_cmin[j][x] += cmin[x]; st.c_cmax[j][x] += cmax[x]; }
            }
            st.cell_smin[i][j] = smin; st.cell_smax[i][j] = smax;
            st.cell_tmin[i][j] = tmin; st.cell_tmax[i][j] = tmax;
            st.cell_cmin[i][j] = cmin; st.cell_cmax[i][j] = cmax;
        }
    }
    // initial accumulators from known cells (row 0 / column 0), weights 1/m for column 0 (row eqs) and row 0 (column eqs)
    for a in 0..r {
        for b in a..r {
            let mut acc = vec![0i32; q];
            let mut rem = 0;
            for j in 0..r {
                if st.known[a][j] && st.known[b][j] {
                    let p = qd.sp(&st.e[a][j], &st.e[b][j]);
                    let w = if j == 0 { m } else { 1 };
                    for x in 0..q { assert_eq!(p[x] % w, 0); acc[x] += p[x] / w; }
                } else {
                    rem += 1;
                }
            }
            st.pacc[a][b] = acc;
            st.prem[a][b] = rem;
            let mut acc = vec![0i32; q];
            let mut rem = 0;
            for i in 0..r {
                if st.known[i][a] && st.known[i][b] {
                    let p = qd.ps(&st.e[i][a], &st.e[i][b]);
                    let w = if i == 0 { m } else { 1 };
                    for x in 0..q { assert_eq!(p[x] % w, 0); acc[x] += p[x] / w; }
                } else {
                    rem += 1;
                }
            }
            st.lacc[a][b] = acc;
            st.lrem[a][b] = rem;
            if st.prem[a][b] == 0 && st.pacc[a][b] != st.lam[a][b] { return st.res; }
            if st.lrem[a][b] == 0 && st.lacc[a][b] != st.lam[a][b] { return st.res; }
        }
    }
    let ncell = st.order.len();
    st.active = vec![Vec::new(); ncell + 1];
    st.active[0] = (0..st.gperm.len() as u16).collect();
    rec2(&mut st, 0);
    st.res
}

fn rec2(st: &mut St2, pos: usize) {
    if st.stop {
        return;
    }
    let qd = st.ins.qd;
    if pos == st.order.len() {
        let bad = check_all(qd, &st.e);
        if bad.is_empty() {
            st.res.sols.push(st.e.clone());
            if st.res.sols.len() >= st.ins.max_sols {
                st.stop = true;
                st.res.complete = false;
            }
        } else {
            panic!("engine2 produced invalid matrix: {:?}", &bad[..bad.len().min(3)]);
        }
        return;
    }
    st.res.nodes += 1;
    let hl = st.res.hist.len() - 1;
    st.res.hist[pos.min(hl)] += 1;
    if st.res.nodes > st.ins.node_limit {
        st.stop = true;
        st.res.complete = false;
        return;
    }
    if st.res.nodes % 5000000 == 0 && std::env::var("PROG").is_ok() {
        let deep = (0..st.order.len()).rev().find(|&k| st.res.hist[k] > 0).unwrap_or(0);
        eprintln!("  progress nodes={} deepest pos={} / {}", st.res.nodes, deep, st.order.len());
    }
    let (i, j) = st.order[pos];
    let n = st.cands[i][j].len();
    for ci in 0..n {
        let v = st.cands[i][j][ci].clone();
        if !lex_ok(st, pos, i, j, &v) {
            continue;
        }
        if assign(st, i, j, &v) {
            rec2(st, pos + 1);
        }
        unassign(st, i, j, &v);
        if st.stop {
            return;
        }
    }
}

fn lex_ok(st: &mut St2, pos: usize, i: usize, j: usize, v: &V) -> bool {
    let q = st.q;
    let rt = if i >= 2 { 0 } else { 1 };
    let ct = if j >= 2 { 0 } else { 1 };
    let mut nact: Vec<u16> = Vec::new();
    let mut img = vec![0i32; q];
    for &gi in st.active[pos].iter() {
        let pm = &st.gperm[gi as usize][rt][ct];
        for x in 0..q {
            img[pm[x]] = v[x];
        }
        match img.cmp(v) {
            std::cmp::Ordering::Less => return false,
            std::cmp::Ordering::Equal => nact.push(gi),
            _ => {}
        }
    }
    st.active[pos + 1] = nact;
    true
}

/// Apply the assignment (always fully applied, so that unassign can undo it); returns false if a check fails.
fn assign(st: &mut St2, i: usize, j: usize, v: &V) -> bool {
    let qd = st.ins.qd;
    let r = st.r;
    let q = st.q;
    let z = qd.z;
    let mut ok = true;
    st.e[i][j] = v.clone();
    st.known[i][j] = true;
    // row equations: pairs (i,k) for k with (k,j) known
    for k in 0..r {
        if k == i || !st.known[k][j] {
            continue;
        }
        let (a, b, t) = if k < i { (k, i, qd.sp(&st.e[k][j], v)) } else { (i, k, qd.sp(v, &st.e[k][j])) };
        for x in 0..q {
            st.pacc[a][b][x] += t[x];
        }
        st.prem[a][b] -= 1;
        if ok {
            if st.prem[a][b] == 0 {
                if st.pacc[a][b] != st.lam[a][b] { ok = false; }
            } else if !le(&st.pacc[a][b], &st.lam[a][b]) { ok = false; }
        }
    }
    {
        let t = qd.sp(v, v);
        for x in 0..q {
            st.pacc[i][i][x] += t[x];
        }
        st.prem[i][i] -= 1;
    }
    // column equations: pairs (j,l) with (i,l) known
    for l in 0..r {
        if l == j || !st.known[i][l] {
            continue;
        }
        let (a, b, t) = if l < j { (l, j, qd.ps(&st.e[i][l], v)) } else { (j, l, qd.ps(v, &st.e[i][l])) };
        for x in 0..q {
            st.lacc[a][b][x] += t[x];
        }
        st.lrem[a][b] -= 1;
        if ok {
            if st.lrem[a][b] == 0 {
                if st.lacc[a][b] != st.lam[a][b] { ok = false; }
            } else if !le(&st.lacc[a][b], &st.lam[a][b]) { ok = false; }
        }
    }
    {
        let t = qd.ps(v, v);
        for x in 0..q {
            st.lacc[j][j][x] += t[x];
        }
        st.lrem[j][j] -= 1;
    }
    // sums and lookahead tables (remove this cell from the "unassigned" sums)
    for x in 0..q {
        if j >= 2 {
            st.rowsum[i][x] += v[x];
            st.r_cmin[i][x] -= st.cell_cmin[i][j][x];
            st.r_cmax[i][x] -= st.cell_cmax[i][j][x];
        }
        if i >= 2 {
            st.colsum[j][x] += v[x];
            st.c_cmin[j][x] -= st.cell_cmin[i][j][x];
            st.c_cmax[j][x] -= st.cell_cmax[i][j][x];
        }
        st.r_smin[i][x] -= st.cell_smin[i][j][x];
        st.r_smax[i][x] -= st.cell_smax[i][j][x];
        st.c_smin[j][x] -= st.cell_tmin[i][j][x];
        st.c_smax[j][x] -= st.cell_tmax[i][j][x];
    }
    for ii in 0..st.irr.len() {
        st.r_nmin[ii][i] -= st.cell_nmin[ii][i][j];
        st.r_nmax[ii][i] -= st.cell_nmax[ii][i][j];
        st.c_nmin[ii][j] -= st.cell_nmin[ii][i][j];
        st.c_nmax[ii][j] -= st.cell_nmax[ii][i][j];
        st.norm[ii][i][j] = st.irr[ii].fro2(&st.irr[ii].rho(v));
    }
    if !ok {
        return false;
    }
    // diagonal equations with lookahead
    for x in 0..q {
        let a = st.pacc[i][i][x];
        if a + st.r_smin[i][x] > st.lam[i][i][x] || a + st.r_smax[i][x] < st.lam[i][i][x] { return false; }
        let b = st.lacc[j][j][x];
        if b + st.c_smin[j][x] > st.lam[j][j][x] || b + st.c_smax[j][x] < st.lam[j][j][x] { return false; }
        if j >= 2 || true {
            let s = st.rowsum[i][x];
            if s + st.r_cmin[i][x] > z || s + st.r_cmax[i][x] < z { return false; }
        }
        if i >= 2 || j >= 1 {
            let s = st.colsum[j][x];
            if s + st.c_cmin[j][x] > z || s + st.c_cmax[j][x] < z { return false; }
        }
    }
    // irreps: diagonal norms with lookahead, Cauchy-Schwarz for pairs through row i and column j
    let nir = st.irr.len();
    for ii in 0..nir {
        let ir = &st.irr[ii];
        let ni = ir.tr(&st.pacc[i][i]);
        let rem_i = st.trd[ii][i] - ni;
        if ni + st.r_nmin[ii][i] > st.trd[ii][i] + EPS || ni + st.r_nmax[ii][i] < st.trd[ii][i] - EPS { return false; }
        let nj = ir.tr(&st.lacc[j][j]);
        let rem_j = st.trd[ii][j] - nj;
        if nj + st.c_nmin[ii][j] > st.trd[ii][j] + EPS || nj + st.c_nmax[ii][j] < st.trd[ii][j] - EPS { return false; }
        // row pairs (i,k), k >= 1
        for k in 1..r {
            if k == i {
                continue;
            }
            let (a, b) = if k < i { (k, i) } else { (i, k) };
            if st.prem[a][b] == 0 {
                continue;
            }
            let rem_k = st.trd[ii][k] - ir.tr(&st.pacc[k][k]);
            // known parts over columns where the term is still missing
            let mut fi = rem_i.max(0.0);
            let mut fk = rem_k.max(0.0);
            for jj in 1..r {
                let ki = st.known[i][jj];
                let kk = st.known[k][jj];
                if ki && !kk { fi += st.norm[ii][i][jj]; }
                if kk && !ki { fk += st.norm[ii][k][jj]; }
            }
            let resid: V = (0..q).map(|x| st.lam[a][b][x] - st.pacc[a][b][x]).collect();
            if ir.fro2(&ir.rho(&resid)) > fi * fk + EPS * (1.0 + fi * fk) { return false; }
        }
        for l in 1..r {
            if l == j {
                continue;
            }
            let (a, b) = if l < j { (l, j) } else { (j, l) };
            if st.lrem[a][b] == 0 {
                continue;
            }
            let rem_l = st.trd[ii][l] - ir.tr(&st.lacc[l][l]);
            let mut fj = rem_j.max(0.0);
            let mut fl = rem_l.max(0.0);
            for i2 in 1..r {
                let kj = st.known[i2][j];
                let kl = st.known[i2][l];
                if kj && !kl { fj += st.norm[ii][i2][j]; }
                if kl && !kj { fl += st.norm[ii][i2][l]; }
            }
            let resid: V = (0..q).map(|x| st.lam[a][b][x] - st.lacc[a][b][x]).collect();
            if ir.fro2(&ir.rho(&resid)) > fj * fl + EPS * (1.0 + fj * fl) { return false; }
        }
    }
    true
}

fn unassign(st: &mut St2, i: usize, j: usize, v: &V) {
    let qd = st.ins.qd;
    let r = st.r;
    let q = st.q;
    for k in 0..r {
        if k == i || !st.known[k][j] {
            continue;
        }
        let (a, b, t) = if k < i { (k, i, qd.sp(&st.e[k][j], v)) } else { (i, k, qd.sp(v, &st.e[k][j])) };
        for x in 0..q {
            st.pacc[a][b][x] -= t[x];
        }
        st.prem[a][b] += 1;
    }
    {
        let t = qd.sp(v, v);
        for x in 0..q {
            st.pacc[i][i][x] -= t[x];
        }
        st.prem[i][i] += 1;
    }
    for l in 0..r {
        if l == j || !st.known[i][l] {
            continue;
        }
        let (a, b, t) = if l < j { (l, j, qd.ps(&st.e[i][l], v)) } else { (j, l, qd.ps(v, &st.e[i][l])) };
        for x in 0..q {
            st.lacc[a][b][x] -= t[x];
        }
        st.lrem[a][b] += 1;
    }
    {
        let t = qd.ps(v, v);
        for x in 0..q {
            st.lacc[j][j][x] -= t[x];
        }
        st.lrem[j][j] += 1;
    }
    for x in 0..q {
        if j >= 2 {
            st.rowsum[i][x] -= v[x];
            st.r_cmin[i][x] += st.cell_cmin[i][j][x];
            st.r_cmax[i][x] += st.cell_cmax[i][j][x];
        }
        if i >= 2 {
            st.colsum[j][x] -= v[x];
            st.c_cmin[j][x] += st.cell_cmin[i][j][x];
            st.c_cmax[j][x] += st.cell_cmax[i][j][x];
        }
        st.r_smin[i][x] += st.cell_smin[i][j][x];
        st.r_smax[i][x] += st.cell_smax[i][j][x];
        st.c_smin[j][x] += st.cell_tmin[i][j][x];
        st.c_smax[j][x] += st.cell_tmax[i][j][x];
    }
    for ii in 0..st.irr.len() {
        st.r_nmin[ii][i] += st.cell_nmin[ii][i][j];
        st.r_nmax[ii][i] += st.cell_nmax[ii][i][j];
        st.c_nmin[ii][j] += st.cell_nmin[ii][i][j];
        st.c_nmax[ii][j] += st.cell_nmax[ii][i][j];
        st.norm[ii][i][j] = 0.0;
    }
    st.known[i][j] = false;
    st.e[i][j] = vec![0; q];
}
