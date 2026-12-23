// Stage B by rows (orbit-matrix style): given S (r x r, S-index, e-rows 0,1, f-cols 0,1),
// enumerate all integer d with
//   d_ij = a_ij (mod 2), |d_ij| <= min(a_ij, 2m - a_ij)
//   row sums = col sums = 0
//   D D^T = n I - 2 J - (m+1) eps eps^T   (eps = (+1,-1,0,...))   -> e-rows equal (D^T eps = 0)
//   D^T D = n I - 2 J - (m+1) phi phi^T                            -> f-cols equal (D phi = 0)
// (derivation: LOG.md section 2, sign character of K/Mbar)
pub fn enumerate_d(s: &Vec<Vec<i64>>, m: i64) -> Vec<Vec<Vec<i64>>> {
    let r = s.len();
    let n = 2 * m + 2;
    let eps = |i: usize| -> i64 { if i == 0 { 1 } else if i == 1 { -1 } else { 0 } };
    let gram = |i: usize, k: usize| -> i64 { (if i == k { n } else { 0 }) - 2 - (m + 1) * eps(i) * eps(k) };
    // candidate rows per row index
    let mut lists: Vec<Vec<Vec<i64>>> = Vec::new();
    for i in 0..r {
        let bound: Vec<i64> = (0..r)
            .map(|j| {
                let mut b = s[i][j].min(2 * m - s[i][j]);
                if i < 2 {
                    // e-rows identical: both rows' bounds/parities
                    b = b.min(s[1 - i][j].min(2 * m - s[1 - i][j]));
                }
                b
            })
            .collect();
        let par: Vec<i64> = (0..r).map(|j| s[i][j] % 2).collect();
        if i < 2 && (0..r).any(|j| s[0][j] % 2 != s[1][j] % 2) {
            return Vec::new();
        }
        if (s[i][0] % 2) != (s[i][1] % 2) {
            return Vec::new(); // f-cols equal needs equal parity
        }
        let tn = gram(i, i);
        let mut out = Vec::new();
        let mut cur = vec![0i64; r];
        fn go(j: usize, r: usize, bound: &Vec<i64>, par: &Vec<i64>, sum: i64, norm: i64, tn: i64, cur: &mut Vec<i64>, out: &mut Vec<Vec<i64>>) {
            if norm > tn {
                return;
            }
            if j == r {
                if sum == 0 && norm == tn {
                    out.push(cur.clone());
                }
                return;
            }
            if j == 1 {
                // f-columns equal
                let v = cur[0];
                if v.abs() <= bound[1] {
                    cur[1] = v;
                    go(2, r, bound, par, sum + v, norm + v * v, tn, cur, out);
                }
                return;
            }
            let b = bound[j];
            let mut v = -b;
            while v <= b {
                if (v - par[j]).rem_euclid(2) == 0 {
                    cur[j] = v;
                    go(j + 1, r, bound, par, sum + v, norm + v * v, tn, cur, out);
                }
                v += 1;
            }
            cur[j] = 0;
        }
        go(0, r, &bound, &par, 0, 0, tn, &mut cur, &mut out);
        lists.push(out);
    }
    let mut sols = Vec::new();
    let mut mat: Vec<Vec<i64>> = Vec::new();
    fn bt(i: usize, r: usize, lists: &Vec<Vec<Vec<i64>>>, gram: &dyn Fn(usize, usize) -> i64, mat: &mut Vec<Vec<i64>>, sols: &mut Vec<Vec<Vec<i64>>>, n: i64, m: i64) {
        let phi = |j: usize| -> i64 { if j == 0 { 1 } else if j == 1 { -1 } else { 0 } };
        let cg = |j: usize, l: usize| -> i64 { (if j == l { n } else { 0 }) - 2 - (m + 1) * phi(j) * phi(l) };
        if i == r {
            // columns: sums 0 and Gram
            for j in 0..r {
                if mat.iter().map(|row| row[j]).sum::<i64>() != 0 {
                    return;
                }
                for l in j..r {
                    if mat.iter().map(|row| row[j] * row[l]).sum::<i64>() != cg(j, l) {
                        return;
                    }
                }
            }
            sols.push(mat.clone());
            return;
        }
        let cands: Vec<Vec<i64>> = if i == 1 { vec![mat[0].clone()] } else { lists[i].clone() };
        for c in cands.iter() {
            if i == 1 && !lists[1].contains(c) {
                continue;
            }
            let mut ok = true;
            for k in 0..i {
                let s: i64 = (0..r).map(|j| c[j] * mat[k][j]).sum();
                if s != gram(k, i) {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            // partial column norms <= target
            for j in 0..r {
                let s: i64 = mat.iter().map(|row| row[j] * row[j]).sum::<i64>() + c[j] * c[j];
                if s > cg(j, j) {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            mat.push(c.clone());
            bt(i + 1, r, lists, gram, mat, sols, n, m);
            mat.pop();
        }
    }
    bt(0, r, &lists, &gram, &mut mat, &mut sols, n, m);
    sols
}
