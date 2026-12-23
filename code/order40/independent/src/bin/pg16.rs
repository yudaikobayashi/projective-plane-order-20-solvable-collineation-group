// 陽性対照: PG(2,16) の中の実在の構造から商の配列を作り、模型の式を幾何で確かめる。
// 座標: アフィン平面 F16^2、l = 無限遠直線、c = 垂直方向の無限遠点。
// (c,l)-elation = (x,y) -> (x, y+g)。c-直線 = 垂直線 x = const。l の c 以外の点 = 傾き m。
// 対照 A(a_tau = 0 型、K = V4): H = {(x,y) -> (x+al, y + th*al*x + ga) : al in F4, ga in th*F4}、Ω = {al = 0}。
// 対照 B(a_tau = 4 型、S = Z4 x Z2): u:(x,y)->(x+1, y+x), b:(x,y)->(x,y+th), N = {y -> y+n : n in <th^2, th^3>}。
use std::io::Write;

fn gmul(a: u8, b: u8) -> u8 {
    let mut r = 0u8;
    let mut a = a;
    let mut b = b;
    while b != 0 {
        if b & 1 == 1 {
            r ^= a;
        }
        b >>= 1;
        a <<= 1;
        if a & 16 != 0 {
            a ^= 0b10011; // x^4 + x + 1
        }
    }
    r
}

fn main() {
    let th = 2u8;
    let om = gmul(gmul(gmul(gmul(th, th), th), th), th); // th^5
    assert_eq!(om, 6);
    let f4 = [0u8, 1, om, gmul(om, om)];
    // F4 の元 c0 + c1*om <-> 番号 c0 + 2 c1(加法 = xor)
    let f4idx = |z: u8| -> usize { f4.iter().position(|&w| w == z).unwrap() };
    for a in 0..4 {
        for b in 0..4 {
            assert_eq!(f4idx(f4[a] ^ f4[b]), a ^ b);
        }
    }
    let cset: Vec<u8> = f4.iter().map(|&a| gmul(th, a)).collect(); // C = th F4
    let in_c = |z: u8| cset.contains(&z);
    // F16 / C の代表 {0,1,4,5}、F16 / F4 の代表 {0,2,8,10}
    let yreps = [0u8, 1, 4, 5];
    let xreps = [0u8, 2, 8, 10];
    let cls_c = |z: u8| -> usize { (0..4).find(|&t| in_c(z ^ yreps[t])).unwrap() };
    // ---------- 対照 A ----------
    let nk = 4;
    let q = 4;
    let qn = 4;
    // v[(o,t)][r*4+k]
    let mut vv = vec![vec![0u8; qn * nk]; 4 * q];
    for o in 0..4 {
        for t in 0..q {
            let (x0, y0) = (xreps[o], yreps[t]);
            for r in 0..qn {
                for k in 0..nk {
                    let al = f4[k];
                    let mr = yreps[r]; // 傾きの代表
                    let m2 = mr ^ gmul(th, al);
                    let k0 = y0 ^ gmul(m2, x0); // 切片
                    // k Y_{r,j} = (m_r + th al, k_j + m_r al + th al^2) mod C
                    let need = k0 ^ gmul(mr, al) ^ gmul(th, gmul(al, al));
                    vv[o * q + t][r * nk + k] = cls_c(need) as u8;
                }
            }
        }
    }
    // 幾何で確かめる: 点類 X_i と u X_i' の共有する直線類の数 = E_u(i,i')(v から)
    let gact = |al: u8, ga: u8, p: (u8, u8)| -> (u8, u8) { (p.0 ^ al, p.1 ^ gmul(gmul(th, al), p.0) ^ ga) };
    let mut bad = 0;
    for i in 0..16 {
        for i2 in 0..16 {
            for u in 0..4 {
                let (x0, y0) = (xreps[i / 4], yreps[i % 4]);
                let (x1, y1) = (xreps[i2 / 4], yreps[i2 % 4]);
                let pts1: Vec<(u8, u8)> = cset.iter().map(|&g| (x0, y0 ^ g)).collect();
                let pts2: Vec<(u8, u8)> = cset.iter().map(|&g| gact(f4[u], 0, (x1, y1 ^ g))).collect();
                let mut classes = std::collections::HashSet::new();
                for p in &pts1 {
                    for p2 in &pts2 {
                        if p.0 == p2.0 {
                            continue;
                        }
                        // 傾き m = (y2-y1)/(x2-x1)
                        let dx = p.0 ^ p2.0;
                        let inv = (1..16u8).find(|&z| gmul(z, dx) == 1).unwrap();
                        let m = gmul(p.1 ^ p2.1, inv);
                        let kk = p.1 ^ gmul(m, p.0);
                        classes.insert((m, cls_c(kk)));
                    }
                }
                let geo = classes.len();
                // v から
                let ui = u; // V4 では逆元 = 自分
                let mut e = 0;
                for r in 0..qn {
                    for k in 0..nk {
                        if vv[i][r * nk + k] == vv[i2][r * nk + (ui ^ k)] {
                            e += 1;
                        }
                    }
                }
                let geo_cnt = if i / 4 == i2 / 4 && u == 0 { if i == i2 { 16 } else { 0 } } else { geo };
                if e != geo_cnt {
                    bad += 1;
                }
            }
        }
    }
    println!("control A (K=V4, PG(2,16)): geometric common-class counts vs E_u from the array: mismatches {}", bad);
    let mut f = std::fs::File::create("runs/pg16_A.txt").unwrap();
    for row in &vv {
        writeln!(f, "{}", row.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).unwrap();
    }
    // ---------- 対照 B ----------
    let nset: Vec<u8> = vec![0, 4, 8, 12];
    let in_n = |z: u8| nset.contains(&z);
    let uact = |p: (u8, u8)| -> (u8, u8) { (p.0 ^ 1, p.1 ^ p.0) };
    let sact = |a: usize, fb: usize, p: (u8, u8)| -> (u8, u8) {
        let mut p = p;
        for _ in 0..a {
            p = uact(p);
        }
        if fb == 1 {
            p.1 ^= th;
        }
        p
    };
    // u^2 = y -> y+1 を確かめる
    assert_eq!(sact(2, 0, (5, 7)), (5, 7 ^ 1));
    let reps8 = [0u8, 2, 4, 6, 8, 10, 12, 14];
    // セル: (f, f', e, e') with T = {w, u w'}, w = u^{2e} b^f
    let mut cells = vec![vec![[0u8; 4]; 8]; 8];
    let mut tset = vec![vec![vec![]; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            let mut t = vec![];
            for a in 0..4 {
                for fb in 0..2 {
                    let p = sact(a, fb, (reps8[i], 0));
                    // 直線類 L_j = {y = m_j x + nu : nu in N}
                    if in_n(p.1 ^ gmul(reps8[j], p.0)) {
                        t.push((a, fb));
                    }
                }
            }
            assert_eq!(t.len(), 2, "cell {} {}", i, j);
            let w = *t.iter().find(|g| g.0 % 2 == 0).unwrap();
            let w2 = *t.iter().find(|g| g.0 % 2 == 1).unwrap();
            cells[i][j] = [w.1 as u8, w2.1 as u8, (w.0 / 2) as u8, ((w2.0 - 1) / 2) as u8];
            tset[i][j] = t;
        }
    }
    // 群環の式: sum_j T_ij^-1 T_i'j
    let smul = |g: (usize, usize), h: (usize, usize)| ((g.0 + h.0) % 4, (g.1 + h.1) % 2);
    let sinv = |g: (usize, usize)| ((4 - g.0) % 4, g.1);
    let mut badb = 0;
    for i in 0..8 {
        for i2 in 0..8 {
            let mut cnt = [[0i32; 2]; 4];
            for j in 0..8 {
                for &g in &tset[i][j] {
                    for &h in &tset[i2][j] {
                        let x = smul(sinv(g), h);
                        cnt[x.0][x.1] += 1;
                    }
                }
            }
            for a in 0..4 {
                for fb in 0..2 {
                    let want = if i != i2 { 4 } else if a == 0 && fb == 0 { 16 } else if a % 2 == 0 { 0 } else { 4 };
                    if cnt[a][fb] != want {
                        badb += 1;
                    }
                }
            }
        }
    }
    println!("control B (S=Z4xZ2, PG(2,16), 8x8): group-ring equations mismatches {}", badb);
    let mut f = std::fs::File::create("runs/pg16_B.txt").unwrap();
    for row in &cells {
        writeln!(f, "{}", row.iter().map(|c| format!("{}{}{}{}", c[0], c[1], c[2], c[3])).collect::<Vec<_>>().join(" ")).unwrap();
    }
}
