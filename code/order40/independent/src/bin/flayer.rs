// a_tau = 4 型の第 1 段: Z4 x Z2 を Ω の中の a^2 で割った商 Z2^2 = <a,b>/<a^2> に射影した「f 層」。
// セル (f, f') (w = a^{2e} b^f, w' = a^{2e'} b^{f'})、X = (-1)^f, Y = (-1)^{f'}。
// 条件(指標 a->±1, b->-1): 行 i != i' で sum_j X X' + Y Y' = 0, sum_j X Y' + Y X' = 0、各行で f = f' のセルが m/2 個。
// 正規化: 行 1 = (00)^{m/2} (01)^{m/2}、他の行は行ごとの操作 {入れ替え, 両方反転} で最小、行 2..m は昇順。
// 引数: m [cap]
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let m: usize = a[1].parse().unwrap();
    let cap: u64 = if a.len() > 2 { a[2].parse().unwrap() } else { u64::MAX };
    let h = m / 2;
    let full = (1u32 << m) - 1;
    let enc = |x: u32, y: u32| -> u64 { ((x as u64) << m) | y as u64 };
    let canon = |x: u32, y: u32| -> u64 {
        let c = [enc(x, y), enc(y, x), enc(x ^ full, y ^ full), enc(y ^ full, x ^ full)];
        *c.iter().min().unwrap()
    };
    let comp = |x: u32, y: u32, x2: u32, y2: u32| -> bool {
        ((x ^ x2).count_ones() + (y ^ y2).count_ones()) as usize == m && ((x ^ y2).count_ones() + (y ^ x2).count_ones()) as usize == m
    };
    let r1 = (0u32, ((1u32 << m) - 1) ^ ((1u32 << h) - 1));
    let mut cands: Vec<(u32, u32)> = vec![];
    for x in 0..=full {
        for y in 0..=full {
            if (m - (x ^ y).count_ones() as usize) != h {
                continue;
            }
            if canon(x, y) != enc(x, y) {
                continue;
            }
            if !comp(r1.0, r1.1, x, y) {
                continue;
            }
            cands.push((x, y));
        }
    }
    cands.sort_by_key(|&(x, y)| enc(x, y));
    let n = cands.len();
    println!("m {} candidates compatible with row 1 (row-canonical): {}", m, n);
    // 隣接(ビット集合)
    let words = (n + 63) / 64;
    let mut adj = vec![vec![0u64; words]; n];
    for i in 0..n {
        for j in i + 1..n {
            if comp(cands[i].0, cands[i].1, cands[j].0, cands[j].1) {
                adj[i][j / 64] |= 1 << (j % 64);
                adj[j][i / 64] |= 1 << (i % 64);
            }
        }
    }
    // 昇順のクリーク(大きさ m-1)を数える
    let mut cnt = vec![0u64; m + 1];
    let mut sols: Vec<Vec<usize>> = vec![];
    fn rec(adj: &Vec<Vec<u64>>, cand: Vec<u64>, depth: usize, need: usize, cnt: &mut Vec<u64>, cur: &mut Vec<usize>, sols: &mut Vec<Vec<usize>>, cap: u64) {
        cnt[depth] += 1;
        if depth == need {
            if (sols.len() as u64) < cap {
                sols.push(cur.clone());
            }
            return;
        }
        let pc: u32 = cand.iter().map(|w| w.count_ones()).sum();
        if (pc as usize) < need - depth {
            return;
        }
        let words = cand.len();
        for wi in 0..words {
            let mut w = cand[wi];
            while w != 0 {
                let b = w.trailing_zeros() as usize;
                w &= w - 1;
                let v = wi * 64 + b;
                // v より大きい候補で v と両立するもの
                let mut nc = vec![0u64; words];
                for k in 0..words {
                    nc[k] = cand[k] & adj[v][k];
                }
                for k in 0..=wi {
                    if k < wi {
                        nc[k] = 0;
                    } else {
                        nc[k] &= if b == 63 { 0 } else { !((1u64 << (b + 1)) - 1) };
                    }
                }
                cur.push(v);
                rec(adj, nc, depth + 1, need, cnt, cur, sols, cap);
                cur.pop();
                if (sols.len() as u64) >= cap {
                    return;
                }
            }
        }
    }
    let mut all = vec![0u64; words];
    for i in 0..n {
        all[i / 64] |= 1 << (i % 64);
    }
    rec(&adj, all, 0, m - 1, &mut cnt, &mut vec![], &mut sols, cap);
    println!("partial f-layers by number of rows (incl. row 1): {:?}", (0..m).map(|d| cnt[d]).collect::<Vec<_>>());
    println!("full f-layers (normalized, with column-symmetry redundancy): {}", cnt[m - 1]);
    let mut f = std::fs::File::create(format!("runs/flayer_m{}.txt", m)).unwrap();
    use std::io::Write;
    for s in &sols {
        let mut rows = vec![r1];
        for &v in s {
            rows.push(cands[v]);
        }
        writeln!(f, "{}", rows.iter().map(|(x, y)| format!("{}:{}", x, y)).collect::<Vec<_>>().join(" ")).unwrap();
    }
}
