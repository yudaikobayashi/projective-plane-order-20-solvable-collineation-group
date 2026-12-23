// Small finite groups given by multiplication tables.
#[derive(Clone)]
pub struct Grp {
    pub ord: usize,
    pub mul: Vec<Vec<usize>>,
    pub inv: Vec<usize>,
    pub name: String,
}

impl Grp {
    pub fn from_mul(name: &str, mul: Vec<Vec<usize>>) -> Grp {
        let ord = mul.len();
        let id = (0..ord).find(|&a| (0..ord).all(|b| mul[a][b] == b && mul[b][a] == b)).expect("no identity");
        assert_eq!(id, 0, "identity must be element 0");
        let mut inv = vec![usize::MAX; ord];
        for a in 0..ord {
            for b in 0..ord {
                if mul[a][b] == 0 {
                    inv[a] = b;
                }
            }
        }
        // associativity check
        for a in 0..ord {
            for b in 0..ord {
                for c in 0..ord {
                    assert_eq!(mul[mul[a][b]][c], mul[a][mul[b][c]]);
                }
            }
        }
        Grp { ord, mul, inv, name: name.to_string() }
    }

    /// semidirect product M x| <u>, u of order 2 acting on M by automorphism `act` (a permutation of M's elements);
    /// M given as an abelian group Z_a1 x ... with elements encoded mixed-radix.
    /// Element (x, s) with s in {0,1} encoded as s*|M| + x. (x,s)(y,s') = (x + u^s(y), s+s').
    pub fn semidirect2(name: &str, madd: &Vec<Vec<usize>>, act: &Vec<usize>) -> Grp {
        let mm = madd.len();
        let ord = 2 * mm;
        let mut mul = vec![vec![0; ord]; ord];
        for a in 0..ord {
            for b in 0..ord {
                let (x, s) = (a % mm, a / mm);
                let (y, t) = (b % mm, b / mm);
                let y2 = if s == 1 { act[y] } else { y };
                let z = madd[x][y2];
                mul[a][b] = ((s + t) % 2) * mm + z;
            }
        }
        Grp::from_mul(name, mul)
    }

    pub fn order_of(&self, a: usize) -> usize {
        let mut x = a;
        let mut k = 1;
        while x != 0 {
            x = self.mul[x][a];
            k += 1;
        }
        k
    }

    /// quotient by a normal subgroup N (list of elements). Returns (Q, proj map K->Q).
    pub fn quotient(&self, nsub: &Vec<usize>) -> (Grp, Vec<usize>) {
        // cosets gN
        let mut cid = vec![usize::MAX; self.ord];
        let mut reps = Vec::new();
        for g in 0..self.ord {
            if cid[g] == usize::MAX {
                let c = reps.len();
                reps.push(g);
                for &n in nsub {
                    cid[self.mul[g][n]] = c;
                }
            }
        }
        // normality check: n^g in N
        for g in 0..self.ord {
            for &n in nsub {
                let c = self.mul[self.mul[self.inv[g]][n]][g];
                assert!(nsub.contains(&c), "not normal");
            }
        }
        let q = reps.len();
        let mut mul = vec![vec![0; q]; q];
        for a in 0..q {
            for b in 0..q {
                mul[a][b] = cid[self.mul[reps[a]][reps[b]]];
            }
        }
        (Grp::from_mul(&format!("{}/N", self.name), mul), cid)
    }
}

pub fn cyclic_add(k: usize) -> Vec<Vec<usize>> {
    (0..k).map(|a| (0..k).map(|b| (a + b) % k).collect()).collect()
}

pub fn z3sq_add() -> Vec<Vec<usize>> {
    // element = a + 3b
    (0..9)
        .map(|x| (0..9).map(|y| ((x % 3 + y % 3) % 3) + 3 * ((x / 3 + y / 3) % 3)).collect())
        .collect()
}

/// K = H/<t> for the five groups of order 36 (|K| = 18) and the n=8 analogues (|K| = 6).
/// Returns (K, list of elements of Mbar (normal Sylow-3), ubar element).
pub fn kgroup(name: &str) -> (Grp, Vec<usize>, usize) {
    let (madd, act): (Vec<Vec<usize>>, Vec<usize>) = match name {
        "Z36" => (cyclic_add(9), (0..9).collect()),
        "Z9x|Z4" => (cyclic_add(9), (0..9).map(|x| (9 - x) % 9).collect()),
        "Z3^2xZ4" => (z3sq_add(), (0..9).collect()),
        "Z3^2x|Z4(-I)" => (z3sq_add(), (0..9).map(|x| ((3 - x % 3) % 3) + 3 * ((3 - x / 3) % 3)).collect()),
        "Z3xDic3" => (z3sq_add(), (0..9).map(|x| (x % 3) + 3 * ((3 - x / 3) % 3)).collect()),
        // n = 8 analogues, |M| = 3
        "Z12" => (cyclic_add(3), vec![0, 1, 2]),
        "Dic3" => (cyclic_add(3), vec![0, 2, 1]),
        _ => panic!("unknown group {}", name),
    };
    let mm = madd.len();
    let g = Grp::semidirect2(name, &madd, &act);
    let mbar: Vec<usize> = (0..mm).collect();
    (g, mbar, mm)
}
