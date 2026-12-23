// K-不変な STD の商の配列(a_tau = 0 型)を CNF にする。
// 水準 i(点軌道 o = i / q の点類 X_i)、スロット s = r*|K| + k(l の点 k R_r)、値 j(R_r を通る直線類 Y_j)。
// v(i,r,k) = j  <=>  X_i と k R_r を結ぶ直線類が k Y_j。
// 主条件: E_u(i,i') = #{(r,k): v(i,r,k) = v(i',r,u^-1 k)} = lam  (u != 1 または軌道が違う)
// 双対条件: #{(i,h): v(i,r,h)=j, v(i,r',h g)=j'} = lam (全水準のとき) / <= lam (一部の水準のとき)  ((r,g) != (r',1))
// 引数: group P Q q lam Pused dual case out.cnf [plant.txt]
use indep40::Group;
use std::collections::HashMap;
use std::io::Write;

struct Cnf {
    nv: usize,
    cls: Vec<Vec<i64>>,
}
impl Cnf {
    fn new_var(&mut self) -> i64 {
        self.nv += 1;
        self.nv as i64
    }
    fn add(&mut self, c: Vec<i64>) {
        self.cls.push(c);
    }
    fn exactly_one(&mut self, lits: &[i64]) {
        self.add(lits.to_vec());
        for a in 0..lits.len() {
            for b in a + 1..lits.len() {
                self.add(vec![-lits[a], -lits[b]]);
            }
        }
    }
    // totalizer(cap で打ち切り)。出力 o[t-1] <-> 和 >= t (t <= cap)
    fn tot(&mut self, lits: &[i64], cap: usize) -> Vec<i64> {
        if lits.len() == 1 {
            return vec![lits[0]];
        }
        let mid = lits.len() / 2;
        let a = self.tot(&lits[..mid], cap);
        let b = self.tot(&lits[mid..], cap);
        let m = (a.len() + b.len()).min(cap);
        let o: Vec<i64> = (0..m).map(|_| self.new_var()).collect();
        // >= 方向
        for i in 0..=a.len() {
            for j in 0..=b.len() {
                let t = i + j;
                if t == 0 || t > m {
                    continue;
                }
                let mut c = vec![o[t - 1]];
                if i > 0 {
                    c.push(-a[i - 1]);
                }
                if j > 0 {
                    c.push(-b[j - 1]);
                }
                self.add(c);
            }
        }
        // <= 方向: 和 >= t なら (a>=i+1 または b>=j+1) で i+j+1 = t
        for i in 0..=a.len() {
            for j in 0..=b.len() {
                let t = i + j + 1;
                if t > m {
                    continue;
                }
                let mut c = vec![-o[t - 1]];
                if i < a.len() {
                    c.push(a[i]);
                }
                if j < b.len() {
                    c.push(b[j]);
                }
                self.add(c);
            }
        }
        o
    }
    fn exactly(&mut self, lits: &[i64], k: usize) {
        assert!(lits.len() >= k);
        let o = self.tot(lits, k + 1);
        if k > 0 {
            self.add(vec![o[k - 1]]);
        }
        if o.len() > k {
            self.add(vec![-o[k]]);
        }
    }
    fn at_most(&mut self, lits: &[i64], k: usize) {
        if lits.len() <= k {
            return;
        }
        let o = self.tot(lits, k + 1);
        self.add(vec![-o[k]]);
    }
}

fn partitions(n: usize, maxp: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut res = vec![];
    for p in (1..=n.min(maxp)).rev() {
        for mut rest in partitions(n - p, p) {
            let mut v = vec![p];
            v.append(&mut rest);
            res.push(v);
        }
    }
    res
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = Group::by_name(&a[1]);
    let p_tot: usize = a[2].parse().unwrap();
    let qn: usize = a[3].parse().unwrap(); // l の点の軌道数
    let q: usize = a[4].parse().unwrap();
    let lam: usize = a[5].parse().unwrap();
    let p_used: usize = a[6].parse().unwrap();
    let dual: bool = a[7] == "1";
    let case: i64 = a[8].parse().unwrap(); // -1 = 場合分けなし
    let out = &a[9];
    let nk = g.n;
    let nl = p_used * q;
    let ns = qn * nk;
    assert_eq!(qn * nk, p_tot * nk); // 点の数 = 直線の数(正方)
    let mut cnf = Cnf { nv: nl * ns * q, cls: vec![] };
    let x = |i: usize, s: usize, j: usize| -> i64 { (1 + (i * ns + s) * q + j) as i64 };
    // 各セルに値 1 個
    for i in 0..nl {
        for s in 0..ns {
            let l: Vec<i64> = (0..q).map(|j| x(i, s, j)).collect();
            cnf.exactly_one(&l);
        }
    }
    // 各スロット・各点軌道で水準 -> 値は全単射
    for o in 0..p_used {
        for s in 0..ns {
            for j in 0..q {
                let l: Vec<i64> = (0..q).map(|t| x(o * q + t, s, j)).collect();
                cnf.exactly_one(&l);
            }
        }
    }
    // 一致変数 m{(i,s),(i',s')}  (s, s' は同じ r)
    let mut mvars: HashMap<(usize, usize, usize, usize), i64> = HashMap::new();
    let mut get_m = |cnf: &mut Cnf, i: usize, s: usize, i2: usize, s2: usize| -> i64 {
        let key = if (i, s) <= (i2, s2) { (i, s, i2, s2) } else { (i2, s2, i, s) };
        if let Some(&v) = mvars.get(&key) {
            return v;
        }
        let m = cnf.new_var();
        for j in 0..q {
            cnf.add(vec![-x(i, s, j), -x(i2, s2, j), m]);
            cnf.add(vec![-m, -x(i, s, j), x(i2, s2, j)]);
            cnf.add(vec![-m, -x(i2, s2, j), x(i, s, j)]);
        }
        mvars.insert(key, m);
        m
    };
    let mut nprim = 0;
    for i in 0..nl {
        for i2 in i..nl {
            for u in 0..nk {
                let same_orbit = i / q == i2 / q;
                if u == 0 && same_orbit {
                    continue;
                }
                if i == i2 && g.inv[u] < u {
                    continue; // E_u(i,i) = E_{u^-1}(i,i)
                }
                let ui = g.inv[u];
                let mut lits = vec![];
                for r in 0..qn {
                    for k in 0..nk {
                        let s = r * nk + k;
                        let s2 = r * nk + g.mul[ui][k];
                        lits.push(get_m(&mut cnf, i, s, i2, s2));
                    }
                }
                cnf.exactly(&lits, lam);
                nprim += 1;
            }
        }
    }
    // 双対条件
    let mut ndual = 0;
    if dual {
        let mut avars: HashMap<(usize, usize, usize, usize, usize), i64> = HashMap::new();
        for r in 0..qn {
            for j in 0..q {
                for r2 in 0..qn {
                    for j2 in 0..q {
                        for gg in 0..nk {
                            if r == r2 && gg == 0 {
                                continue;
                            }
                            // (r,j,r2,j2,g) と (r2,j2,r,j,g^-1) は同じ
                            let me = (r, j, r2, j2, gg);
                            let other = (r2, j2, r, j, g.inv[gg]);
                            if other < me {
                                continue;
                            }
                            let mut lits = vec![];
                            for i in 0..nl {
                                for h in 0..nk {
                                    let s = r * nk + h;
                                    let s2 = r2 * nk + g.mul[h][gg];
                                    let key = if (s, j) <= (s2, j2) { (i, s, j, s2, j2) } else { (i, s2, j2, s, j) };
                                    let v = if let Some(&v) = avars.get(&key) {
                                        v
                                    } else {
                                        let v = cnf.new_var();
                                        cnf.add(vec![-v, x(i, s, j)]);
                                        cnf.add(vec![-v, x(i, s2, j2)]);
                                        cnf.add(vec![v, -x(i, s, j), -x(i, s2, j2)]);
                                        avars.insert(key, v);
                                        v
                                    };
                                    lits.push(v);
                                }
                            }
                            if p_used == p_tot {
                                cnf.exactly(&lits, lam);
                            } else {
                                cnf.at_most(&lits, lam);
                            }
                            ndual += 1;
                        }
                    }
                }
            }
        }
    }
    // 対称性の破り
    // (1) 各 r で値の付け替え: 軌道 0 の水準はスロット (r,1) で恒等
    // case = -2 なら対称性の破りを一切入れない(植え込みの検査用)
    if case != -2 {
        for r in 0..qn {
            for t in 0..q {
                cnf.add(vec![x(t, r * nk, t)]);
            }
        }
        // (2) 軌道 o>=1 の水準の付け替え: スロット (0,1) で恒等
        for o in 1..p_used {
            for t in 0..q {
                cnf.add(vec![x(o * q + t, 0, t)]);
            }
        }
    }
    // (3) 残る同時共役 pi: 軌道 1 のスロット (1,1) の置換を巡回型の代表に
    let parts = partitions(q, q);
    if case >= 0 {
        assert!(p_used >= 2 && qn >= 2);
        let pt = &parts[case as usize];
        let mut sigma = vec![0usize; q];
        let mut st = 0;
        for &len in pt {
            for t in 0..len {
                sigma[st + t] = st + (t + 1) % len;
            }
            st += len;
        }
        for t in 0..q {
            cnf.add(vec![x(q + t, nk, sigma[t])]);
        }
        eprintln!("case {} cycle type {:?} sigma {:?}", case, pt, sigma);
    }
    // 植え込み(対照): plant ファイルの値 v(i,s) を単位節に(指定された分だけ)
    if a.len() > 10 {
        let txt = std::fs::read_to_string(&a[10]).unwrap();
        let mut cnt = 0;
        for line in txt.lines() {
            let w: Vec<usize> = line.split_whitespace().map(|t| t.parse().unwrap()).collect();
            if w.len() == 3 && w[0] < nl {
                cnf.add(vec![x(w[0], w[1], w[2])]);
                cnt += 1;
            }
        }
        eprintln!("planted {} units", cnt);
    }
    let mut f = std::io::BufWriter::new(std::fs::File::create(out).unwrap());
    writeln!(f, "p cnf {} {}", cnf.nv, cnf.cls.len()).unwrap();
    for c in &cnf.cls {
        for l in c {
            write!(f, "{} ", l).unwrap();
        }
        writeln!(f, "0").unwrap();
    }
    eprintln!(
        "levels {} slots {} vars {} clauses {} primal {} dual {} (x vars 1..{})",
        nl, ns, cnf.nv, cnf.cls.len(), nprim, ndual, nl * ns * q
    );
}
