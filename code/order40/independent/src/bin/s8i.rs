// a_tau = 4 型(位数 40、tau が elation)の Z4 x Z2 上の m x m 配列の独立な再計算。
// S = <a> x <b> (a^4 = b^2 = 1)、Ω = {1, a^2, b, a^2 b}。セル T = {w, a w'}、w = a^{2e} b^f、w' = a^{2e'} b^{f'}。
// 条件: sum_j T_ij^-1 T_i'j = lam S (i != i')、sum_j T_ij^-1 T_ij = m*2 + lam (S - Ω)、lam = m/2。
// モード count1 m      : 行 1 と両立する行の個数(群環の係数で直接、半分ずつの照合)
// モード search m tag  : 第 1 段 f 層(商 S/<a^2> への射影)を安定化群つきで順序生成 → 第 2 段 e 層
use std::collections::HashMap;
use std::io::Write;
use std::time::Instant;

// S の元 (p, f) = a^p b^f、番号 p + 4 f
fn smul(x: usize, y: usize) -> usize {
    ((x % 4 + y % 4) % 4) + 4 * ((x / 4 + y / 4) % 2)
}
fn sinv(x: usize) -> usize {
    ((4 - x % 4) % 4) + 4 * (x / 4)
}
// セル (f, f', e, e') -> 2 元
fn cell_elems(c: usize) -> [usize; 2] {
    let (f, f2, e, e2) = (c & 1, c >> 1 & 1, c >> 2 & 1, c >> 3 & 1);
    let w = 2 * e + 4 * f;
    let w2 = smul(1, 2 * e2 + 4 * f2);
    [w, w2]
}

fn count1(m: usize) {
    let h = m / 2;
    let lam = m / 2;
    // 行 1: 前半 {1, a}、後半 {1, ab}  (セル番号: f=f'=e=e'=0 -> 0、f'=1 -> 2)
    let row1: Vec<usize> = (0..m).map(|j| if j < h { 0 } else { 2 }).collect();
    // 係数ベクトル: 対(行 1 と) 8 成分 + 自己の S∖Ω 4 成分。5 ビットずつ
    let vec_of = |cols: &[usize], cells: &[usize]| -> u64 {
        let mut cnt = [0u64; 12];
        for (t, &j) in cols.iter().enumerate() {
            let a1 = cell_elems(row1[j]);
            let a2 = cell_elems(cells[t]);
            for &x in &a1 {
                for &y in &a2 {
                    cnt[smul(sinv(x), y)] += 1;
                }
            }
            for &x in &a2 {
                for &y in &a2 {
                    let z = smul(sinv(x), y);
                    if z % 2 == 1 {
                        // S∖Ω = a の奇数乗
                        cnt[8 + (z % 4) / 2 + 2 * (z / 4)] += 1;
                    }
                }
            }
        }
        let mut v = 0u64;
        for k in 0..12 {
            v |= cnt[k] << (5 * k);
        }
        v
    };
    let left: Vec<usize> = (0..h).collect();
    let right: Vec<usize> = (h..m).collect();
    let enum_half = |cols: &Vec<usize>| -> HashMap<u64, u64> {
        let mut mp = HashMap::new();
        let n = cols.len();
        let mut cells = vec![0usize; n];
        for code in 0..(16usize.pow(n as u32)) {
            let mut c = code;
            for t in 0..n {
                cells[t] = c % 16;
                c /= 16;
            }
            *mp.entry(vec_of(cols, &cells)).or_insert(0) += 1;
        }
        mp
    };
    let ml = enum_half(&left);
    let mr = enum_half(&right);
    let mut tgt = 0u64;
    for k in 0..12 {
        tgt |= (lam as u64) << (5 * k);
    }
    let mut total = 0u64;
    for (v, c) in &ml {
        if let Some(c2) = mr.get(&(tgt.wrapping_sub(*v))) {
            // 桁あふれなしを確かめる
            let s = v + (tgt - v);
            if s == tgt {
                total += c * c2;
            }
        }
    }
    // 繰り下がりの誤検出を防ぐため、成分ごとに確かめ直す
    let mut total2 = 0u64;
    for (v, c) in &ml {
        let mut need = 0u64;
        let mut ok = true;
        for k in 0..12 {
            let a = (v >> (5 * k)) & 31;
            if a > lam as u64 {
                ok = false;
                break;
            }
            need |= (lam as u64 - a) << (5 * k);
        }
        if ok {
            if let Some(c2) = mr.get(&need) {
                total2 += c * c2;
            }
        }
    }
    println!("m {} rows compatible with row 1 (all 16^m cells): {} (check {})  / 8 (row translations) = {}", m, total2, total, total2 as f64 / 8.0);
}

// ---------------- 第 1 段: f 層 ----------------
// セル c = f + 2 f' (0..3)。操作 0 id, 1 入れ替え, 2 両方反転, 3 入れ替え+反転
fn op(o: usize, c: usize) -> usize {
    let (f, f2) = (c & 1, c >> 1);
    let (f, f2) = match o {
        0 => (f, f2),
        1 => (f2, f),
        2 => (f ^ 1, f2 ^ 1),
        _ => (f2 ^ 1, f ^ 1),
    };
    f + 2 * f2
}

#[derive(Clone)]
struct St {
    class: Vec<usize>, // 列のクラス(連続区間)
    allowed: Vec<u8>,  // 列ごとに許される操作(ビット)
}

fn canon(row: &[usize], st: &St, m: usize) -> Vec<usize> {
    let mut best: Option<Vec<usize>> = None;
    for ro in 0..4 {
        let mut r: Vec<usize> = (0..m)
            .map(|j| {
                let c = op(ro, row[j]);
                (0..4).filter(|&o| st.allowed[j] >> o & 1 == 1).map(|o| op(o, c)).min().unwrap()
            })
            .collect();
        // クラスの中で昇順
        let mut j = 0;
        while j < m {
            let mut k = j;
            while k < m && st.class[k] == st.class[j] {
                k += 1;
            }
            r[j..k].sort();
            j = k;
        }
        if best.as_ref().map_or(true, |b| r < *b) {
            best = Some(r);
        }
    }
    best.unwrap()
}

fn refine(st: &St, row: &[usize], m: usize) -> St {
    let mut class = vec![0usize; m];
    let mut nc = 0;
    for j in 0..m {
        if j > 0 && !(st.class[j] == st.class[j - 1] && row[j] == row[j - 1]) {
            nc += 1;
        }
        class[j] = nc;
    }
    let allowed = (0..m)
        .map(|j| {
            let mut a = 0u8;
            for o in 0..4 {
                if st.allowed[j] >> o & 1 == 1 && op(o, row[j]) == row[j] {
                    a |= 1 << o;
                }
            }
            a
        })
        .collect();
    St { class, allowed }
}

fn xy(row: &[usize]) -> (u32, u32) {
    let mut x = 0u32;
    let mut y = 0u32;
    for (j, &c) in row.iter().enumerate() {
        x |= ((c & 1) as u32) << j;
        y |= ((c >> 1) as u32) << j;
    }
    (x, y)
}

fn fcomp(a: (u32, u32), b: (u32, u32), m: usize) -> bool {
    ((a.0 ^ b.0).count_ones() + (a.1 ^ b.1).count_ones()) as usize == m && ((a.0 ^ b.1).count_ones() + (a.1 ^ b.0).count_ones()) as usize == m
}

fn flayers(m: usize) -> Vec<Vec<(u32, u32)>> {
    let h = m / 2;
    let row1: Vec<usize> = (0..m).map(|j| if j < h { 0 } else { 2 }).collect();
    let r1 = xy(&row1);
    // 行 1 の固定群: 前半の列は入れ替え、後半は 入れ替え+反転
    let st0 = St { class: (0..m).map(|j| if j < h { 0 } else { 1 }).collect(), allowed: vec![15; m] };
    let st1 = refine(&st0, &row1, m);
    let mut all: Vec<Vec<usize>> = vec![];
    for code in 0..(4usize.pow(m as u32)) {
        let mut c = code;
        let row: Vec<usize> = (0..m)
            .map(|_| {
                let v = c % 4;
                c /= 4;
                v
            })
            .collect();
        let p = xy(&row);
        if (p.0 ^ p.1).count_ones() as usize != h {
            continue;
        }
        if !fcomp(r1, p, m) {
            continue;
        }
        all.push(row);
    }
    let mut out = vec![];
    let mut chosen: Vec<Vec<usize>> = vec![row1.clone()];
    let mut nodes = vec![0u64; m + 1];
    fn rec(m: usize, st: &St, cands: &Vec<Vec<usize>>, chosen: &mut Vec<Vec<usize>>, out: &mut Vec<Vec<(u32, u32)>>, nodes: &mut Vec<u64>) {
        nodes[chosen.len()] += 1;
        if chosen.len() == m {
            out.push(chosen.iter().map(|r| xy(r)).collect());
            return;
        }
        if cands.len() < m - chosen.len() {
            return;
        }
        // 標準形を一度ずつ
        let cf: Vec<Vec<usize>> = cands.iter().map(|r| canon(r, st, m)).collect();
        for (i, r) in cands.iter().enumerate() {
            if cf[i] != *r {
                continue;
            }
            // 次の行: r と両立、かつ (この段の)標準形が r 以上
            let pr = xy(r);
            let nxt: Vec<Vec<usize>> = cands
                .iter()
                .enumerate()
                .filter(|(k, r2)| cf[*k] >= *r && fcomp(pr, xy(r2), m))
                .map(|(_, r2)| r2.clone())
                .collect();
            let st2 = refine(st, r, m);
            chosen.push(r.clone());
            rec(m, &st2, &nxt, chosen, out, nodes);
            chosen.pop();
        }
    }
    rec(m, &st1, &all, &mut chosen, &mut out, &mut nodes);
    eprintln!("f-layer: candidates after row 1: {}  nodes by rows {:?}", all.len(), &nodes[1..]);
    out
}

// ---------------- 第 2 段: e 層 ----------------
// 行 i の (e, e') ビット列。C1: (E, E')、C2: (E X, E' Y) が「複素アダマール型」の直交
fn ecomp(e1: u32, e1b: u32, e2: u32, e2b: u32, m: usize) -> bool {
    ((e1 ^ e2).count_ones() + (e1b ^ e2b).count_ones()) as usize == m && (e1 ^ e2b).count_ones() == (e1b ^ e2).count_ones()
}

fn stage2(fl: &Vec<(u32, u32)>, m: usize, maxrows: &mut Vec<u64>, sols: &mut Vec<Vec<(u32, u32)>>, logf: &mut std::fs::File, fidx: usize, t0: &Instant, done: &std::collections::HashSet<(usize, u32)>, ckf: &mut std::fs::File) {
    let full = (1u32 << m) - 1;
    // 正規化: 行 1 の e = 0(列の a^2)、行 i>=2 の e_{i1} = 0(行の a^2)、e'_{11} = 0(共役 a -> a^3)
    // 行 1 の e' を全部試す
    // b -> a^2 b は f 層を保ち、行 1 の e' を後半で反転する(行 1 の f' = 0^h 1^h)ので、e' の最上位ビット = 0 に限る
    let topbit = 1u32 << (m - 1);
    let mut ndone = 0;
    for e1b in 0..(1u32 << m) {
        if e1b & 1 == 1 || e1b & topbit != 0 {
            continue;
        }
        ndone += 1;
        if done.contains(&(fidx, e1b)) {
            continue;
        }
        let nsol_before = sols.len();
        // 行 i の候補(行 1 と両立): 列を半分ずつ列挙して照合
        let mut cands: Vec<Vec<(u32, u32)>> = vec![];
        let mut dead = false;
        let h = m / 2;
        let (x1, y1) = fl[0];
        for i in 1..m {
            let (xi, yi) = fl[i];
            let contrib = |j: usize, ej: u32, ebj: u32| -> u32 {
                let b = |mask: u32| (mask >> j) & 1;
                let a1 = ej + (ebj ^ b(e1b));
                let a2 = 16 + ebj - (ej ^ b(e1b));
                let b1 = (ej ^ b(xi) ^ b(x1)) + (ebj ^ b(yi) ^ b(e1b) ^ b(y1));
                let b2 = 16 + (b(x1) ^ ebj ^ b(yi)) - (b(e1b) ^ b(y1) ^ ej ^ b(xi));
                a1 | a2 << 8 | b1 << 16 | b2 << 24
            };
            let half = |lo: usize, hi: usize| -> Vec<(u32, u32, u32)> {
                // (sig, e bits, eb bits)、オフセットは列ごとに 16 ずつ足されるので後で引く
                let n = hi - lo;
                let mut out = vec![];
                for code in 0..(1u32 << (2 * n)) {
                    let mut e = 0u32;
                    let mut eb = 0u32;
                    let mut sig = 0u32;
                    let mut okc = true;
                    for t in 0..n {
                        let j = lo + t;
                        let ej = code >> (2 * t) & 1;
                        let ebj = code >> (2 * t + 1) & 1;
                        if j == 0 && ej == 1 {
                            okc = false;
                            break;
                        }
                        e |= ej << j;
                        eb |= ebj << j;
                        // オフセットを除いた差分で足す
                        sig = sig.wrapping_add(contrib(j, ej, ebj).wrapping_sub(16 << 8 | 16 << 24));
                    }
                    if okc {
                        out.push((sig, e, eb));
                    }
                }
                out
            };
            let l = half(0, h);
            let r = half(h, m);
            let mut mp: HashMap<u32, Vec<(u32, u32)>> = HashMap::new();
            for &(sg, e, eb) in &r {
                mp.entry(sg).or_default().push((e, eb));
            }
            let tgt = (m as u32) | (m as u32) << 16;
            let mut c = vec![];
            for &(sg, e, eb) in &l {
                if let Some(v) = mp.get(&tgt.wrapping_sub(sg)) {
                    for &(e2, eb2) in v {
                        let (ee, eeb) = (e | e2, eb | eb2);
                        // 念のため直接の式で確かめる
                        if ecomp(0, e1b, ee, eeb, m) && ecomp(x1, e1b ^ y1, ee ^ xi, eeb ^ yi, m) {
                            c.push((ee, eeb));
                        }
                    }
                }
            }
            if c.is_empty() {
                dead = true;
            }
            cands.push(c);
        }
        if dead {
            maxrows[1] += 1;
            writeln!(ckf, "fl {} e1b {} nodes 0 sols 0 dead", fidx, e1b).unwrap();
            ckf.flush().unwrap();
            continue;
        }
        // 多部グラフのクリーク(各行から 1 つ)。候補の少ない行から
        let mut chosen: Vec<Option<(u32, u32)>> = vec![None; m - 1];
        fn rec(fl: &Vec<(u32, u32)>, m: usize, cands: &Vec<Vec<(u32, u32)>>, chosen: &mut Vec<Option<(u32, u32)>>, depth: usize, maxrows: &mut Vec<u64>, sols: &mut Vec<Vec<(u32, u32)>>, e1b: u32) {
            maxrows[depth + 1] += 1;
            // 未定の行で候補最少
            let mut best = usize::MAX;
            let mut bi = usize::MAX;
            for i in 0..m - 1 {
                if chosen[i].is_none() && cands[i].len() < best {
                    best = cands[i].len();
                    bi = i;
                }
            }
            if bi == usize::MAX {
                let mut s = vec![(0u32, e1b)];
                for c in chosen.iter() {
                    s.push(c.unwrap());
                }
                sols.push(s);
                return;
            }
            if best == 0 {
                return;
            }
            for &c in &cands[bi] {
                // 他の行の候補を絞る
                let mut nc: Vec<Vec<(u32, u32)>> = cands.clone();
                let mut ok = true;
                for i in 0..m - 1 {
                    if i == bi || chosen[i].is_some() {
                        continue;
                    }
                    let (xa, ya) = fl[bi + 1];
                    let (xb, yb) = fl[i + 1];
                    nc[i] = cands[i]
                        .iter()
                        .copied()
                        .filter(|&d| ecomp(c.0, c.1, d.0, d.1, m) && ecomp(c.0 ^ xa, c.1 ^ ya, d.0 ^ xb, d.1 ^ yb, m))
                        .collect();
                    if nc[i].is_empty() {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    maxrows[depth + 2] += 1;
                    continue;
                }
                chosen[bi] = Some(c);
                rec(fl, m, &nc, chosen, depth + 1, maxrows, sols, e1b);
                chosen[bi] = None;
            }
        }
        let before: u64 = maxrows.iter().sum();
        rec(fl, m, &cands, &mut chosen, 1, maxrows, sols, e1b);
        let after: u64 = maxrows.iter().sum();
        writeln!(ckf, "fl {} e1b {} nodes {} sols {}", fidx, e1b, after - before, sols.len() - nsol_before).unwrap();
        ckf.flush().unwrap();
        if ndone % 16 == 0 {
            writeln!(logf, "    f-layer {} e1b {} ({}/{}) cand sizes {:?} nodes {} sols {} [{:.1}s]", fidx, e1b, ndone, 1u32 << (m - 2), cands.iter().map(|c| c.len()).collect::<Vec<_>>(), after - before, sols.len(), t0.elapsed().as_secs_f64()).unwrap();
            logf.flush().unwrap();
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let m: usize = a[2].parse().unwrap();
    if a[1] == "checkcells" {
        // 実在の配列(pg16 の出力: セルは f f' e e' の 4 文字)を指標の式で確かめる
        let txt = std::fs::read_to_string(&a[3]).unwrap();
        let rows: Vec<Vec<[u32; 4]>> = txt
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| l.split_whitespace().map(|c| { let b: Vec<u32> = c.chars().map(|ch| ch.to_digit(10).unwrap()).collect(); [b[0], b[1], b[2], b[3]] }).collect())
            .collect();
        let mask = |i: usize, k: usize| -> u32 { (0..m).map(|j| rows[i][j][k] << j).sum() };
        let mut bad = 0;
        for i in 0..m {
            if (mask(i, 0) ^ mask(i, 1)).count_ones() as usize != m / 2 { bad += 1; }
            for i2 in i + 1..m {
                if !fcomp((mask(i, 0), mask(i, 1)), (mask(i2, 0), mask(i2, 1)), m) { bad += 1; }
                if !ecomp(mask(i, 2), mask(i, 3), mask(i2, 2), mask(i2, 3), m) { bad += 1; }
                if !ecomp(mask(i, 2) ^ mask(i, 0), mask(i, 3) ^ mask(i, 1), mask(i2, 2) ^ mask(i2, 0), mask(i2, 3) ^ mask(i2, 1), m) { bad += 1; }
            }
        }
        println!("checkcells m {} violations {}", m, bad);
        return;
    }
    if a[1] == "iso" {
        // f 層 0 と f 層 k が対称性(行・列の置換、行・列ごとの操作、y の反転)で移り合うかを探す
        let fls = flayers(m);
        let cellm = |fl: &Vec<(u32, u32)>| -> Vec<Vec<usize>> {
            (0..m).map(|i| (0..m).map(|j| ((fl[i].0 >> j & 1) | (fl[i].1 >> j & 1) << 1) as usize).collect()).collect()
        };
        let f0 = cellm(&fls[0]);
        for k in 1..fls.len() {
            let fk = cellm(&fls[k]);
            let mut found: Option<String> = None;
            for g in 0..2 {
                let gc = |c: usize| if g == 1 { c ^ 2 } else { c };
                // A[j] = 可能な (旧列, 列の操作) のビット集合(10 列 x 4 操作 = 40 ビット)
                fn rec(i: usize, m: usize, f0: &Vec<Vec<usize>>, fk: &Vec<Vec<usize>>, gc: &dyn Fn(usize) -> usize, used: u32, a: Vec<u64>, sig: &mut Vec<(usize, usize)>) -> bool {
                    if i == m {
                        // 列の全単射を探す
                        fn mt(j: usize, m: usize, a: &Vec<u64>, usedc: u32) -> bool {
                            if j == m { return true; }
                            for oc in 0..m { if usedc >> oc & 1 == 0 && (a[j] >> (4 * oc)) & 15 != 0 && mt(j + 1, m, a, usedc | 1 << oc) { return true; } }
                            false
                        }
                        return mt(0, m, &a, 0);
                    }
                    for r in 0..m {
                        if used >> r & 1 == 1 { continue; }
                        for ro in 0..4 {
                            let mut na = a.clone();
                            let mut ok = true;
                            for j in 0..m {
                                let mut keep = 0u64;
                                for oc in 0..m {
                                    for go in 0..4 {
                                        if (a[j] >> (4 * oc + go)) & 1 == 1 && op(go, op(ro, gc(fk[r][oc]))) == f0[i][j] { keep |= 1 << (4 * oc + go); }
                                    }
                                }
                                na[j] = keep;
                                if keep == 0 { ok = false; break; }
                            }
                            if !ok { continue; }
                            sig.push((r, ro));
                            if rec(i + 1, m, f0, fk, gc, used | 1 << r, na, sig) { return true; }
                            sig.pop();
                        }
                    }
                    false
                }
                let a0 = vec![(1u64 << (4 * m)) - 1; m];
                let mut sig = vec![];
                if rec(0, m, &f0, &fk, &gc, 0, a0, &mut sig) {
                    found = Some(format!("g {} rows(old row, row op) {:?}", g, sig));
                    break;
                }
            }
            println!("f-layer {} equivalent to f-layer 0: {}", k, found.unwrap_or("NO".to_string()));
        }
        return;
    }
    if a[1] == "dumpf" {
        // f 層を書き出し、不変量(A の台の行どうしの交わりの分布、列どうしも)を出す
        let fls = flayers(m);
        let mut f = std::fs::File::create(format!("runs/flayers_m{}.txt", m)).unwrap();
        for (k, fl) in fls.iter().enumerate() {
            // A の台 = f == f' の位置
            let sup: Vec<u32> = fl.iter().map(|&(x, y)| !(x ^ y) & ((1u32 << m) - 1)).collect();
            let mut hist = vec![0; m + 1];
            for i in 0..m {
                for i2 in i + 1..m {
                    hist[(sup[i] & sup[i2]).count_ones() as usize] += 1;
                }
            }
            let col: Vec<u32> = (0..m).map(|j| (0..m).map(|i| ((sup[i] >> j) & 1) << i).sum()).collect();
            let mut hc = vec![0; m + 1];
            for j in 0..m {
                for j2 in j + 1..m {
                    hc[(col[j] & col[j2]).count_ones() as usize] += 1;
                }
            }
            // 3 行の交わり
            let mut h3 = vec![0; m + 1];
            for i in 0..m { for i2 in i+1..m { for i3 in i2+1..m { h3[(sup[i] & sup[i2] & sup[i3]).count_ones() as usize] += 1; } } }
            writeln!(f, "flayer {} rows {}", k, fl.iter().map(|(x, y)| format!("{}:{}", x, y)).collect::<Vec<_>>().join(" ")).unwrap();
            writeln!(f, "  row-support intersections {:?} column {:?} triple {:?}", hist, hc, h3).unwrap();
            for i in 0..m {
                let row: String = (0..m).map(|j| { let c = (fl[i].0 >> j & 1) | (fl[i].1 >> j & 1) << 1; ["0", "1", "2", "3"][c as usize] }).collect();
                writeln!(f, "  {}", row).unwrap();
            }
        }
        println!("dumped {}", fls.len());
        return;
    }
    if a[1] == "count1" {
        count1(m);
        return;
    }
    let tag = &a[3];
    let t0 = Instant::now();
    let fls = flayers(m);
    let mut logf = std::fs::OpenOptions::new().create(true).append(true).open(format!("{}.log", tag)).unwrap();
    writeln!(logf, "m {} f-layers (orderly, stabilizer chain): {} [{:.1}s]", m, fls.len(), t0.elapsed().as_secs_f64()).unwrap();
    println!("m {} f-layers: {}", m, fls.len());
    // f 層の列の条件(完全な配列なら自動)を確かめる
    let mut colbad = 0;
    for fl in &fls {
        for j in 0..m {
            for j2 in j + 1..m {
                let col = |jj: usize| -> (u32, u32) {
                    let mut x = 0;
                    let mut y = 0;
                    for (i, &(xi, yi)) in fl.iter().enumerate() {
                        x |= (xi >> jj & 1) << i;
                        y |= (yi >> jj & 1) << i;
                    }
                    (x, y)
                };
                if !fcomp(col(j), col(j2), m) {
                    colbad += 1;
                }
            }
        }
    }
    writeln!(logf, "column conditions violated: {}", colbad).unwrap();
    let mut solf = std::fs::OpenOptions::new().create(true).append(true).open(format!("{}.sol", tag)).unwrap();
    let flo: usize = if a.len() > 4 { a[4].parse().unwrap() } else { 0 };
    let fhi: usize = if a.len() > 5 { a[5].parse().unwrap() } else { usize::MAX };
    let ckpath = format!("{}.ck", tag);
    let mut done: std::collections::HashSet<(usize, u32)> = std::collections::HashSet::new();
    if let Ok(txt) = std::fs::read_to_string(&ckpath) {
        for l in txt.lines() {
            let w: Vec<&str> = l.split_whitespace().collect();
            if w.len() >= 4 && w[0] == "fl" {
                done.insert((w[1].parse().unwrap(), w[3].parse().unwrap()));
            }
        }
    }
    let mut ckf = std::fs::OpenOptions::new().create(true).append(true).open(&ckpath).unwrap();
    let mut maxrows = vec![0u64; m + 2];
    let mut nsol = 0;
    for (k, fl) in fls.iter().enumerate() {
        if k < flo || k >= fhi {
            continue;
        }
        let mut sols = vec![];
        stage2(fl, m, &mut maxrows, &mut sols, &mut logf, k, &t0, &done, &mut ckf);
        for s in &sols {
            // 群環の式で直接確かめる
            let cells: Vec<Vec<usize>> = (0..m)
                .map(|i| (0..m).map(|j| ((fl[i].0 >> j & 1) | (fl[i].1 >> j & 1) << 1 | (s[i].0 >> j & 1) << 2 | (s[i].1 >> j & 1) << 3) as usize).collect())
                .collect();
            let mut ok = true;
            for i in 0..m {
                for i2 in 0..m {
                    let mut cnt = [0usize; 8];
                    for j in 0..m {
                        for &x in &cell_elems(cells[i][j]) {
                            for &y in &cell_elems(cells[i2][j]) {
                                cnt[smul(sinv(x), y)] += 1;
                            }
                        }
                    }
                    for z in 0..8 {
                        let want = if i != i2 { m / 2 } else if z == 0 { 2 * m } else if z % 2 == 0 { 0 } else { m / 2 };
                        if cnt[z] != want {
                            ok = false;
                        }
                    }
                }
            }
            writeln!(solf, "flayer {} groupring_ok {} {}", k, ok, cells.iter().map(|r| r.iter().map(|c| format!("{:x}", c)).collect::<String>()).collect::<Vec<_>>().join(" ")).unwrap();
        }
        nsol += sols.len();
        if true {
            writeln!(logf, "  f-layer {} done, solutions so far {}, stage-2 nodes by rows {:?} [{:.1}s]", k, nsol, &maxrows[1..=m], t0.elapsed().as_secs_f64()).unwrap();
            logf.flush().unwrap();
        }
    }
    writeln!(logf, "FINAL m {} f-layers {} full arrays {} stage-2 nodes by rows {:?} [{:.1}s]", m, fls.len(), nsol, &maxrows[1..=m], t0.elapsed().as_secs_f64()).unwrap();
    println!("FINAL m {} f-layers {} full arrays {}", m, fls.len(), nsol);
}
