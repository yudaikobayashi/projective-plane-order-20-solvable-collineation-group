// Stage A: K-orbit matrix S on the (m+1) regular point orbits on the lines of script-M
// and the (m+1) regular line orbits through script-R.
// Rows 0,1 = the two rows with e_i = 1 (P1/P2-line of x_i is a Fano line), columns 0,1 = f_j = 1.
// Conditions (derived in LOG.md section 2):
//   row sums = col sums = 2m, entries in [0,2m]
//   S S^T = n I + (4m-2) J - m e e^T - (2j-e)(2j-e)^T,   S^T S likewise with f
//   S f = 4j - 2e,   S^T e = 4j - 2f
use crate::canon;

pub struct Par {
    pub m: usize,
    pub n: i64,
    pub r: usize,
}

impl Par {
    pub fn new(m: usize) -> Par {
        Par { m, n: 2 * m as i64 + 2, r: m + 1 }
    }
    pub fn e(&self, i: usize) -> i64 {
        if i < 2 { 1 } else { 0 }
    }
    pub fn gram(&self, i: usize, k: usize) -> i64 {
        let m = self.m as i64;
        let d = if i == k { self.n } else { 0 };
        let (ei, ek) = (self.e(i), self.e(k));
        d + 4 * m - 2 - m * ei * ek - (2 - ei) * (2 - ek)
    }
}

fn gen_rows(p: &Par, e: i64) -> Vec<Vec<i64>> {
    let target_norm = p.gram(if e == 1 { 0 } else { 2 }, if e == 1 { 0 } else { 2 });
    let mut out = Vec::new();
    let mut cur = vec![0i64; p.r];
    fn go(p: &Par, idx: usize, rem: i64, norm: i64, tn: i64, e: i64, cur: &mut Vec<i64>, out: &mut Vec<Vec<i64>>) {
        if idx == p.r {
            if rem == 0 && norm == tn && (std::env::var("NOSF").is_ok() || cur[0] + cur[1] == 4 - 2 * e) {
                out.push(cur.clone());
            }
            return;
        }
        for v in 0..=rem.min(2 * p.m as i64) {
            if norm + v * v > tn {
                break;
            }
            cur[idx] = v;
            go(p, idx + 1, rem - v, norm + v * v, tn, e, cur, out);
        }
        cur[idx] = 0;
    }
    go(p, 0, 2 * p.m as i64, 0, target_norm, e, &mut cur, &mut out);
    // sort descending lex so that the lex-order constraint is easy
    out.sort_by(|a, b| b.cmp(a));
    out
}

pub fn enumerate(p: &Par) -> Vec<Vec<Vec<i64>>> {
    let rows_e = gen_rows(p, 1);
    let rows_n = gen_rows(p, 0);
    eprintln!("stageA m={} candidate rows: e-type {}, other {}", p.m, rows_e.len(), rows_n.len());
    let mut sols = Vec::new();
    let mut mat: Vec<Vec<i64>> = Vec::new();
    rec(p, &rows_e, &rows_n, &mut mat, &mut sols);
    sols
}

fn col_ok_partial(p: &Par, mat: &Vec<Vec<i64>>, complete: bool) -> bool {
    let r = p.r;
    let h = mat.len();
    let two_m = 2 * p.m as i64;
    for j in 0..r {
        let s: i64 = mat.iter().map(|row| row[j]).sum();
        if s > two_m || (complete && s != two_m) {
            return false;
        }
    }
    // column e-sum: rows 0,1
    if h >= 2 && std::env::var("NOSF").is_err() {
        for j in 0..r {
            if mat[0][j] + mat[1][j] != 4 - 2 * p.e(j) {
                return false;
            }
        }
    }
    for j in 0..r {
        for l in j..r {
            let s: i64 = mat.iter().map(|row| row[j] * row[l]).sum();
            let t = p.gram(j, l);
            if s > t || (complete && s != t) {
                return false;
            }
        }
    }
    true
}

fn rec(p: &Par, rows_e: &Vec<Vec<i64>>, rows_n: &Vec<Vec<i64>>, mat: &mut Vec<Vec<i64>>, sols: &mut Vec<Vec<Vec<i64>>>) {
    let i = mat.len();
    if i == p.r {
        if col_ok_partial(p, mat, true) {
            sols.push(mat.clone());
        }
        return;
    }
    let cands = if i < 2 { rows_e } else { rows_n };
    for cand in cands {
        // lex non-increasing within block
        if (i == 1 || i >= 3) && cand > &mat[i - 1] {
            continue;
        }
        // column refinement: columns in same block, identical so far, must be non-increasing
        let mut ok = true;
        for j in 0..p.r - 1 {
            if canon::block_of(j) != canon::block_of(j + 1) {
                continue;
            }
            let same = mat.iter().all(|row| row[j] == row[j + 1]);
            if same && cand[j] < cand[j + 1] {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        // inner products with previous rows
        for k in 0..i {
            let s: i64 = (0..p.r).map(|j| cand[j] * mat[k][j]).sum();
            if s != p.gram(i, k) {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        mat.push(cand.clone());
        if col_ok_partial(p, mat, false) {
            rec(p, rows_e, rows_n, mat, sols);
        }
        mat.pop();
    }
}
