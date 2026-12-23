// Irreducible unitary representations of Q that are nontrivial on T (|T| = 3, |Q| = 6),
// used only for pruning (Cauchy-Schwarz / norm bounds). Soundness: prune only with a margin EPS.
use crate::engine::QData;

#[derive(Clone, Copy, Debug)]
pub struct C(pub f64, pub f64);
impl C {
    fn add(self, o: C) -> C { C(self.0 + o.0, self.1 + o.1) }
    fn mul(self, o: C) -> C { C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0) }
    fn sc(self, k: f64) -> C { C(self.0 * k, self.1 * k) }
    fn n2(self) -> f64 { self.0 * self.0 + self.1 * self.1 }
}
pub type M2 = [[C; 2]; 2];
const Z: C = C(0.0, 0.0);

fn mm(a: &M2, b: &M2, d: usize) -> M2 {
    let mut o = [[Z; 2]; 2];
    for i in 0..d { for j in 0..d { for k in 0..d { o[i][j] = o[i][j].add(a[i][k].mul(b[k][j])); } } }
    o
}

pub struct Irrep {
    pub dim: usize,
    pub mats: Vec<M2>,
    pub chi_re: Vec<f64>,
}

impl Irrep {
    pub fn rho(&self, v: &[i32]) -> M2 {
        let mut o = [[Z; 2]; 2];
        for w in 0..v.len() {
            if v[w] != 0 {
                for i in 0..self.dim { for j in 0..self.dim { o[i][j] = o[i][j].add(self.mats[w][i][j].sc(v[w] as f64)); } }
            }
        }
        o
    }
    pub fn fro2(&self, a: &M2) -> f64 {
        let mut s = 0.0;
        for i in 0..self.dim { for j in 0..self.dim { s += a[i][j].n2(); } }
        s
    }
    /// Re tr rho(v)
    pub fn tr(&self, v: &[i32]) -> f64 {
        (0..v.len()).map(|w| v[w] as f64 * self.chi_re[w]).sum()
    }
}

pub fn irreps(qd: &QData) -> Vec<Irrep> {
    let g = &qd.g;
    let q = g.ord;
    let tset: Vec<usize> = (0..q).filter(|&x| qd.in_t[x]).collect();
    if q == 2 && tset.len() == 1 {
        // stage B: the sign character (u -> -1) carries all information beyond the totals
        let mats: Vec<M2> = (0..q).map(|x| { let mut m = [[Z; 2]; 2]; m[0][0] = C(if qd.in_t[x] { 1.0 } else { -1.0 }, 0.0); m }).collect();
        return vec![Irrep { dim: 1, chi_re: mats.iter().map(|m| m[0][0].0).collect(), mats }];
    }
    if tset.len() != 3 || q != 6 {
        return Vec::new();
    }
    let t = tset.iter().cloned().find(|&x| x != 0).unwrap();
    let u = (0..q).find(|&x| !qd.in_t[x] && g.mul[x][x] == 0).unwrap();
    let pw = |x: usize, k: usize| { let mut y = 0; for _ in 0..k { y = g.mul[y][x]; } y };
    // element index -> (a,b) with element = t^a u^b
    let mut ab = vec![(0usize, 0usize); q];
    for a in 0..3 { for b in 0..2 { ab[g.mul[pw(t, a)][pw(u, b)]] = (a, b); } }
    let conj = g.mul[g.mul[u][t]][g.inv[u]];
    let abelian = conj == t;
    if !abelian { assert_eq!(conj, g.inv[t]); }
    let th = 2.0 * std::f64::consts::PI / 3.0;
    let mut out = Vec::new();
    if abelian {
        for s in [1.0f64, -1.0] {
            let mats: Vec<M2> = (0..q).map(|x| {
                let (a, b) = ab[x];
                let mut m = [[Z; 2]; 2];
                m[0][0] = C((th * a as f64).cos(), (th * a as f64).sin()).sc(if b == 1 { s } else { 1.0 });
                m
            }).collect();
            out.push(Irrep { dim: 1, chi_re: mats.iter().map(|m| m[0][0].0).collect(), mats });
        }
    } else {
        let r: M2 = [[C(th.cos(), 0.0), C(-th.sin(), 0.0)], [C(th.sin(), 0.0), C(th.cos(), 0.0)]];
        let f: M2 = [[C(1.0, 0.0), Z], [Z, C(-1.0, 0.0)]];
        let id: M2 = [[C(1.0, 0.0), Z], [Z, C(1.0, 0.0)]];
        let mats: Vec<M2> = (0..q).map(|x| {
            let (a, b) = ab[x];
            let mut m = id;
            for _ in 0..a { m = mm(&m, &r, 2); }
            if b == 1 { m = mm(&m, &f, 2); }
            m
        }).collect();
        out.push(Irrep { dim: 2, chi_re: mats.iter().map(|m| m[0][0].0 + m[1][1].0).collect(), mats });
    }
    // verify homomorphism and unitarity
    for ir in &out {
        for x in 0..q { for y in 0..q {
            let p = mm(&ir.mats[x], &ir.mats[y], ir.dim);
            let w = &ir.mats[g.mul[x][y]];
            for i in 0..ir.dim { for j in 0..ir.dim {
                assert!((p[i][j].0 - w[i][j].0).abs() < 1e-9 && (p[i][j].1 - w[i][j].1).abs() < 1e-9, "not a homomorphism");
            } }
        } }
        // rho(x^-1) = rho(x)^dagger
        for x in 0..q {
            let a = &ir.mats[x];
            let b = &ir.mats[g.inv[x]];
            for i in 0..ir.dim { for j in 0..ir.dim {
                assert!((a[i][j].0 - b[j][i].0).abs() < 1e-9 && (a[i][j].1 + b[j][i].1).abs() < 1e-9, "not unitary");
            } }
        }
    }
    out
}

impl C {
    pub fn conj(self) -> C { C(self.0, -self.1) }
    pub fn sub(self, o: C) -> C { C(self.0 - o.0, self.1 - o.1) }
    pub fn addp(self, o: C) -> C { self.add(o) }
    pub fn mulp(self, o: C) -> C { self.mul(o) }
    pub fn inv(self) -> C { let n = self.n2(); C(self.0 / n, -self.1 / n) }
}

/// inverse of (A + lam I) for a Hermitian PSD n x n matrix A (row-major), Gauss-Jordan with partial pivoting
pub fn herm_inv_ridge(a: &Vec<C>, n: usize, lam: f64) -> Vec<C> {
    let mut m = a.clone();
    for i in 0..n { m[i * n + i] = m[i * n + i].addp(C(lam, 0.0)); }
    let mut inv = vec![Z; n * n];
    for i in 0..n { inv[i * n + i] = C(1.0, 0.0); }
    for col in 0..n {
        let mut piv = col;
        for r in col..n { if m[r * n + col].n2() > m[piv * n + col].n2() { piv = r; } }
        if piv != col {
            for c in 0..n { m.swap(col * n + c, piv * n + c); inv.swap(col * n + c, piv * n + c); }
        }
        let d = m[col * n + col].inv();
        for c in 0..n { m[col * n + c] = m[col * n + c].mulp(d); inv[col * n + c] = inv[col * n + c].mulp(d); }
        for r in 0..n {
            if r != col {
                let f = m[r * n + col];
                if f.n2() != 0.0 {
                    for c in 0..n {
                        m[r * n + c] = m[r * n + c].sub(f.mulp(m[col * n + c]));
                        inv[r * n + c] = inv[r * n + c].sub(f.mulp(inv[col * n + c]));
                    }
                }
            }
        }
    }
    inv
}
