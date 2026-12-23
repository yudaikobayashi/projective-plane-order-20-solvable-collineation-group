// 群(乗積表)と自己同型
pub struct Group {
    pub n: usize,
    pub mul: Vec<Vec<usize>>,
    pub inv: Vec<usize>,
}

impl Group {
    pub fn from_mul(mul: Vec<Vec<usize>>) -> Group {
        let n = mul.len();
        // 単位元は 0 と約束
        for a in 0..n {
            assert_eq!(mul[0][a], a);
            assert_eq!(mul[a][0], a);
        }
        let mut inv = vec![0; n];
        for a in 0..n {
            for b in 0..n {
                if mul[a][b] == 0 {
                    inv[a] = b;
                }
            }
        }
        // 結合律
        for a in 0..n {
            for b in 0..n {
                for c in 0..n {
                    assert_eq!(mul[mul[a][b]][c], mul[a][mul[b][c]]);
                }
            }
        }
        Group { n, mul, inv }
    }
    pub fn by_name(name: &str) -> Group {
        match name {
            "z10" => Group::from_mul((0..10).map(|a| (0..10).map(|b| (a + b) % 10).collect()).collect()),
            // D10: 元 (a,e) = r^a s^e, 番号 a + 5e。(a,e)(b,f) = (a + (-1)^e b, e+f)
            "d10" => Group::from_mul(
                (0..10)
                    .map(|x| {
                        (0..10)
                            .map(|y| {
                                let (a, e) = (x % 5, x / 5);
                                let (b, f) = (y % 5, y / 5);
                                let c = if e == 0 { (a + b) % 5 } else { (a + 5 - b) % 5 };
                                c + 5 * ((e + f) % 2)
                            })
                            .collect()
                    })
                    .collect(),
            ),
            "v4" => Group::from_mul((0..4).map(|a| (0..4).map(|b| a ^ b).collect()).collect()),
            _ => panic!("unknown group {}", name),
        }
    }
    // 全自己同型(全単射の総当たりを生成元で枝刈り)
    pub fn automorphisms(&self) -> Vec<Vec<usize>> {
        let n = self.n;
        // 生成元を貪欲に
        let mut gens: Vec<usize> = vec![];
        let mut sub = vec![0usize];
        loop {
            if sub.len() == n {
                break;
            }
            let g = (0..n).find(|x| !sub.contains(x)).unwrap();
            gens.push(g);
            // 閉包
            let mut s = sub.clone();
            s.push(g);
            loop {
                let mut add = vec![];
                for &a in &s {
                    for &b in &s {
                        let c = self.mul[a][b];
                        if !s.contains(&c) && !add.contains(&c) {
                            add.push(c);
                        }
                    }
                }
                if add.is_empty() {
                    break;
                }
                s.extend(add);
            }
            sub = s;
        }
        let mut res = vec![];
        let mut imgs = vec![0usize; gens.len()];
        self.aut_rec(&gens, &mut imgs, 0, &mut res);
        res
    }
    fn aut_rec(&self, gens: &[usize], imgs: &mut Vec<usize>, d: usize, res: &mut Vec<Vec<usize>>) {
        if d == gens.len() {
            // 語で写像を広げる
            let n = self.n;
            let mut phi = vec![usize::MAX; n];
            phi[0] = 0;
            let mut changed = true;
            while changed {
                changed = false;
                for a in 0..n {
                    if phi[a] == usize::MAX {
                        continue;
                    }
                    for (gi, &g) in gens.iter().enumerate() {
                        let b = self.mul[a][g];
                        let v = self.mul[phi[a]][imgs[gi]];
                        if phi[b] == usize::MAX {
                            phi[b] = v;
                            changed = true;
                        } else if phi[b] != v {
                            return;
                        }
                    }
                }
            }
            let mut seen = vec![false; n];
            for &v in &phi {
                if seen[v] {
                    return;
                }
                seen[v] = true;
            }
            for a in 0..n {
                for b in 0..n {
                    if phi[self.mul[a][b]] != self.mul[phi[a]][phi[b]] {
                        return;
                    }
                }
            }
            res.push(phi);
            return;
        }
        for v in 0..self.n {
            imgs[d] = v;
            self.aut_rec(gens, imgs, d + 1, res);
        }
    }
}
