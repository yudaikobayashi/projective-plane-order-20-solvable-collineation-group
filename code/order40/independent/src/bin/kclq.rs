// a_tau = 0 型の商の配列を「行 0 の代表 + 両立する行のクリーク探索」で調べる(独立な再計算)。
// 行 = 1 水準分の値 v(r,k) (r = l の点の軌道, k in K)。
// E_u(a,b) = sum_{r,j} |D^r_{aj} ∩ u D^r_{bj}| (D^r_{aj} = {k : v_a(r,k) = j})。
// 条件: 自己 E_u(a,a) = lam (u != 1)、同じ点軌道 E_1 = 0 かつ E_u = lam (u != 1)、違う点軌道 E_u = lam (全 u)。
// 使い方: kclq GROUP P Q q lam Pused lo hi tag     (代表 lo..hi を処理、tag.ck / tag.sol / tag.log)
//         kclq GROUP P Q q lam check FILE          (配列ファイルの検査: 行ごとに Q*|K| 個の値、P*q 行)
use indep40::Group;
use std::collections::HashMap;
use std::io::Write;
use std::time::Instant;

const FB: u32 = 6; // 1 成分 6 ビット(上位 1 ビットは番兵)

struct Ctx {
    g: Group,
    nk: usize,
    qn: usize, // l の点の軌道数 Q
    q: usize,
    lam: usize,
    tl: Vec<Vec<usize>>, // tl[u][k] = u*k
}

fn translate(ctx: &Ctx, u: usize, m: u16) -> u16 {
    let mut r = 0u16;
    for k in 0..ctx.nk {
        if m >> k & 1 == 1 {
            r |= 1 << ctx.tl[u][k];
        }
    }
    r
}

// 制限成長列(初出順の番号付け)
fn rgs(vals: &[u8]) -> Vec<u8> {
    let mut map = [255u8; 16];
    let mut nxt = 0u8;
    vals.iter()
        .map(|&x| {
            if map[x as usize] == 255 {
                map[x as usize] = nxt;
                nxt += 1;
            }
            map[x as usize]
        })
        .collect()
}

fn code_of(parts: &[Vec<u8>]) -> u64 {
    let mut c = 0u64;
    for p in parts {
        for &x in p {
            c = c * 8 + x as u64;
        }
    }
    c
}


#[derive(Clone)]
struct Cand {
    v: Vec<u8>,            // Q*nk
    d: Vec<u16>,           // [r*q + j]
    t: Vec<u16>,           // [u*(Q*q) + r*q + j]
}

fn make_cand(ctx: &Ctx, v: Vec<u8>) -> Cand {
    let (nk, qn, q) = (ctx.nk, ctx.qn, ctx.q);
    let mut d = vec![0u16; qn * q];
    for r in 0..qn {
        for k in 0..nk {
            d[r * q + v[r * nk + k] as usize] |= 1 << k;
        }
    }
    let mut t = vec![0u16; nk * qn * q];
    for u in 0..nk {
        for x in 0..qn * q {
            t[u * qn * q + x] = translate(ctx, u, d[x]);
        }
    }
    Cand { v, d, t }
}

fn compat(ctx: &Ctx, a: &Cand, b: &Cand, same: bool) -> bool {
    let w = ctx.qn * ctx.q;
    for u in 0..ctx.nk {
        let mut s = 0u32;
        let tb = &b.t[u * w..(u + 1) * w];
        for x in 0..w {
            s += (a.d[x] & tb[x]).count_ones();
        }
        let tg = if same && u == 0 { 0 } else { ctx.lam as u32 };
        if s != tg {
            return false;
        }
    }
    true
}

// 定義どおりの検査(別の書き方): 全水準の値 vv[i][r*nk+k]
fn full_check(ctx: &Ctx, vv: &[Vec<u8>], p_used: usize, p_tot: usize) -> (bool, bool) {
    let (nk, qn, q, lam) = (ctx.nk, ctx.qn, ctx.q, ctx.lam);
    let nl = vv.len();
    let mut ok = true;
    for i in 0..nl {
        for i2 in 0..nl {
            for u in 0..nk {
                let ui = ctx.g.inv[u];
                let mut e = 0;
                for r in 0..qn {
                    for k in 0..nk {
                        if vv[i][r * nk + k] == vv[i2][r * nk + ctx.g.mul[ui][k]] {
                            e += 1;
                        }
                    }
                }
                let tg = if i / q == i2 / q && u == 0 {
                    if i == i2 { nk * qn } else { 0 }
                } else {
                    lam
                };
                if e != tg {
                    ok = false;
                }
            }
        }
    }
    // 双対: #{(i,h): v(i,r,h)=j, v(i,r2,h g)=j2} = lam(全水準)/ <= lam(一部)
    let mut dual_ok = true;
    for r in 0..qn {
        for j in 0..q {
            for r2 in 0..qn {
                for j2 in 0..q {
                    for gg in 0..nk {
                        if r == r2 && gg == 0 {
                            continue;
                        }
                        let mut c = 0;
                        for i in 0..nl {
                            for h in 0..nk {
                                if vv[i][r * nk + h] as usize == j && vv[i][r2 * nk + ctx.g.mul[h][gg]] as usize == j2 {
                                    c += 1;
                                }
                            }
                        }
                        if (p_used == p_tot && c != lam) || c > lam {
                            dual_ok = false;
                        }
                    }
                }
            }
        }
    }
    (ok, dual_ok)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let g = Group::by_name(&a[1]);
    let p_tot: usize = a[2].parse().unwrap();
    let qn: usize = a[3].parse().unwrap();
    let q: usize = a[4].parse().unwrap();
    let lam: usize = a[5].parse().unwrap();
    let nk = g.n;
    let tl: Vec<Vec<usize>> = (0..nk).map(|u| (0..nk).map(|k| g.mul[u][k]).collect()).collect();
    let ctx = Ctx { g, nk, qn, q, lam, tl };
    if a[6] == "check" {
        let txt = std::fs::read_to_string(&a[7]).unwrap();
        let vv: Vec<Vec<u8>> = txt
            .lines()
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
            .map(|l| l.split_whitespace().map(|t| t.parse().unwrap()).collect())
            .collect();
        let pu = vv.len() / q;
        let (ok, dok) = full_check(&ctx, &vv, pu, p_tot);
        println!("check levels {} primal {} dual {}", vv.len(), ok, dok);
        return;
    }
    let p_used: usize = a[6].parse().unwrap();
    let lo: usize = a[7].parse().unwrap();
    let hi_arg: usize = a[8].parse().unwrap();
    let tag = &a[9];
    let t0 = Instant::now();
    let mut logf = std::fs::OpenOptions::new().create(true).append(true).open(format!("{}.log", tag)).unwrap();
    macro_rules! log {
        ($($x:tt)*) => {{ let s = format!($($x)*); println!("{}", s); writeln!(logf, "{}", s).unwrap(); logf.flush().unwrap(); }}
    }
    // ---- 1. 1 つの r の分割(RGS、ブロック数 <= q)と自己ベクトル ----
    let pack = |vals: &[usize]| -> u64 {
        let mut x = 0u64;
        for (u, &c) in vals.iter().enumerate() {
            x |= (c as u64) << (FB * u as u32);
        }
        x
    };
    let mut guard = 0u64;
    for u in 0..nk {
        guard |= 1u64 << (FB * u as u32 + FB - 1);
    }
    let mut parts1: Vec<Vec<u8>> = vec![];
    {
        let mut cur = vec![0u8; nk];
        fn rec(d: usize, mx: u8, nk: usize, q: usize, cur: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
            if d == nk {
                out.push(cur.clone());
                return;
            }
            for x in 0..=mx.min(q as u8 - 1) {
                cur[d] = x;
                rec(d + 1, if x == mx { mx + 1 } else { mx }, nk, q, cur, out);
            }
        }
        cur[0] = 0;
        rec(1, 1, nk, q, &mut cur, &mut parts1);
    }
    let selfvec = |p: &[u8]| -> Vec<usize> {
        (0..nk)
            .map(|u| (0..nk).filter(|&k| p[k] == p[ctx.tl[ctx.g.inv[u]][k]]).count())
            .collect()
    };
    let sv1: Vec<Vec<usize>> = parts1.iter().map(|p| selfvec(p)).collect();
    // ---- 2. 行(r ごとの分割の組)で自己条件 E_u = lam (u != 1) ----
    let mut target_self = vec![lam; nk];
    target_self[0] = 0; // u = 1 成分は使わない(0 として扱う)
    let sv1p: Vec<u64> = sv1
        .iter()
        .map(|s| {
            let mut s2 = s.clone();
            s2[0] = 0;
            pack(&s2)
        })
        .collect();
    let tself = pack(&target_self);
    let le = |v: u64, t: u64| -> bool { ((t | guard) - v) & guard == guard };
    let good1: Vec<usize> = (0..parts1.len()).filter(|&i| le(sv1p[i], tself)).collect();
    // r の組を再帰で(Q は小さい)。半分ずつ: 前半の組を全部、後半は表引き
    let h1 = qn / 2;
    let h2 = qn - h1;
    fn combos(good: &[usize], vecs: &[u64], depth: usize, cur: &mut Vec<usize>, acc: u64, out: &mut Vec<(Vec<usize>, u64)>, t: u64, guard: u64) {
        if depth == 0 {
            out.push((cur.clone(), acc));
            return;
        }
        for &i in good {
            let s = acc + vecs[i];
            if ((t | guard) - s) & guard != guard {
                continue;
            }
            cur.push(i);
            combos(good, vecs, depth - 1, cur, s, out, t, guard);
            cur.pop();
        }
    }
    let mut c1 = vec![];
    combos(&good1, &sv1p, h1, &mut vec![], 0, &mut c1, tself, guard);
    let mut c2 = vec![];
    combos(&good1, &sv1p, h2, &mut vec![], 0, &mut c2, tself, guard);
    let mut map2: HashMap<u64, Vec<usize>> = HashMap::new();
    for (i, (_, s)) in c2.iter().enumerate() {
        map2.entry(*s).or_default().push(i);
    }
    let mut rows: Vec<Vec<usize>> = vec![]; // r ごとの parts1 の番号
    for (p, s) in &c1 {
        if !le(*s, tself) {
            continue;
        }
        if let Some(l) = map2.get(&(tself - s)) {
            for &i in l {
                let mut r = p.clone();
                r.extend(c2[i].0.iter());
                rows.push(r);
            }
        }
    }
    let falling = |b: usize| -> u64 { (0..b).map(|t| (q - t) as u64).product() };
    let nblocks = |p: &[u8]| -> usize { *p.iter().max().unwrap() as usize + 1 };
    let labeled: u64 = rows.iter().map(|r| r.iter().map(|&i| falling(nblocks(&parts1[i]))).product::<u64>()).sum();
    log!("[{}] group n={} P={} Q={} q={} lam={} Pused={}", tag, nk, p_tot, qn, q, lam, p_used);
    log!("rows (unlabeled = tuples of set partitions, one per r): {}  labeled rows: {}  set partitions per r with self<=lam: {}", rows.len(), labeled, good1.len());
    // ---- 3. 標準形(左右のずらし、Aut K、r の置換、値の付け替え)----
    let auts = ctx.g.automorphisms();
    log!("|Aut K| = {}", auts.len());
    // 変換 k -> a*phi(k)*b の表
    let mut maps: Vec<Vec<Vec<usize>>> = vec![]; // maps[(phi,a)][b][k]
    for phi in &auts {
        for aa in 0..nk {
            let mut mb = vec![];
            for b in 0..nk {
                mb.push((0..nk).map(|k| ctx.g.mul[ctx.g.mul[aa][phi[k]]][b]).collect::<Vec<usize>>());
            }
            maps.push(mb);
        }
    }
    // 1 つの r の分割ごとに、(phi,a) ごとの min_b の符号を前計算
    let pidx: HashMap<Vec<u8>, usize> = parts1.iter().enumerate().map(|(i, p)| (p.clone(), i)).collect();
    let _ = &pidx;
    let mut used_parts: Vec<usize> = rows.iter().flatten().copied().collect();
    used_parts.sort();
    used_parts.dedup();
    let mut slot_of = vec![usize::MAX; parts1.len()];
    for (i, &p) in used_parts.iter().enumerate() {
        slot_of[p] = i;
    }
    let nm = maps.len();
    // 置換を平たく: perms[mi*nk + b] = [k -> a phi(k) b]
    let mut perms: Vec<[u8; 16]> = vec![];
    for mb in &maps {
        for mk in mb {
            let mut arr = [0u8; 16];
            for k in 0..nk {
                arr[k] = mk[k] as u8;
            }
            perms.push(arr);
        }
    }
    let mut minb = vec![u64::MAX; nm * used_parts.len()];
    for (ui, &pi) in used_parts.iter().enumerate() {
        let p = &parts1[pi];
        for mi in 0..nm {
            let mut bm = u64::MAX;
            for bb in 0..nk {
                let pm = &perms[mi * nk + bb];
                let mut map = [255u8; 16];
                let mut nxt = 0u8;
                let mut c = 0u64;
                let mut full = true;
                for k in 0..nk {
                    let x = p[pm[k] as usize] as usize;
                    if map[x] == 255 {
                        map[x] = nxt;
                        nxt += 1;
                    }
                    c = c * 8 + map[x] as u64;
                    if bm != u64::MAX && c > bm >> (3 * (nk - 1 - k)) {
                        full = false; // 接頭辞が既に大きい
                        break;
                    }
                }
                if full && c < bm {
                    bm = c;
                }
            }
            minb[mi * used_parts.len() + ui] = bm;
        }
    }
    let nup = used_parts.len();
    let canon_row = |r: &[usize]| -> u64 {
        let mut best = u64::MAX;
        for mi in 0..nm {
            let mut per_r = [0u64; 8];
            for (t, &pi) in r.iter().enumerate() {
                per_r[t] = minb[mi * nup + slot_of[pi]];
            }
            per_r[..r.len()].sort_unstable();
            let mut c = 0u64;
            for &x in &per_r[..r.len()] {
                c = c * (1u64 << (3 * nk)) + x;
            }
            if c < best {
                best = c;
            }
        }
        best
    };
    let mut ccodes: Vec<u64> = rows.iter().map(|r| canon_row(r)).collect();
    let mut reps: Vec<u64> = ccodes.clone();
    reps.sort();
    reps.dedup();
    let rep_idx: HashMap<u64, usize> = reps.iter().enumerate().map(|(i, &c)| (c, i)).collect();
    // 代表の行そのもの: 自分の code == 標準形 のもの
    let mut rep_row: Vec<usize> = vec![usize::MAX; reps.len()];
    for (i, r) in rows.iter().enumerate() {
        let mut c = 0u64;
        for &pi in r {
            c = c * (1u64 << (3 * nk)) + code_of(&[parts1[pi].clone()]);
        }
        if let Some(&ri) = rep_idx.get(&c) {
            if ccodes[i] == c && rep_row[ri] == usize::MAX {
                rep_row[ri] = i;
            }
        }
    }
    assert!(rep_row.iter().all(|&x| x != usize::MAX));
    // 使う分割ごとのブロックの平行移動 tbp[ui][t*nk + u]
    let tbp: Vec<Vec<u16>> = used_parts
        .iter()
        .map(|&pi| {
            let p = &parts1[pi];
            let nbp = nblocks(p);
            let mut out = vec![0u16; nbp * nk];
            for t in 0..nbp {
                let mut m = 0u16;
                for k in 0..nk {
                    if p[k] as usize == t {
                        m |= 1 << k;
                    }
                }
                for u in 0..nk {
                    out[t * nk + u] = translate(&ctx, u, m);
                }
            }
            out
        })
        .collect();
    let row_canon: Vec<usize> = ccodes.iter().map(|c| rep_idx[c]).collect();
    let row_parts: Vec<Vec<usize>> = rows.iter().map(|r| r.iter().map(|&pi| slot_of[pi]).collect()).collect();
    // Q = 2 用: 行 (ui0, ui1) -> 標準形の番号、使う分割の自己ベクトル
    // 行 (ui0, ui1) -> 標準形の番号: ui0 ごとの区間に (ui1, 番号) を昇順で
    let mut partners: Vec<(u32, u32, u32)> = vec![];
    if qn == 2 {
        for (ri, rp) in row_parts.iter().enumerate() {
            partners.push((rp[0] as u32, rp[1] as u32, row_canon[ri] as u32));
        }
        partners.sort_unstable();
    }
    let mut pstart = vec![0u32; used_parts.len() + 1];
    for &(a0, _, _) in &partners {
        pstart[a0 as usize + 1] += 1;
    }
    for i in 0..used_parts.len() {
        pstart[i + 1] += pstart[i];
    }
    let row_canon_of = |ui0: u32, ui1: u32| -> Option<u32> {
        let sl = &partners[pstart[ui0 as usize] as usize..pstart[ui0 as usize + 1] as usize];
        sl.binary_search_by_key(&ui1, |e| e.1).ok().map(|k| sl[k].2)
    };
    let sv_used: Vec<u64> = used_parts.iter().map(|&pi| sv1p[pi]).collect();
    let mut classes: Vec<(u64, Vec<usize>)> = vec![];
    let mut classes_map: HashMap<u64, usize> = HashMap::new();
    for (ui, &sv) in sv_used.iter().enumerate() {
        let k = *classes_map.entry(sv).or_insert_with(|| {
            classes.push((sv, vec![]));
            classes.len() - 1
        });
        classes[k].1.push(ui);
    }
    // 分割ごと・位置 r ごとに、その分割を含む行の標準形の番号の最大
    let mut maxc: Vec<Vec<usize>> = vec![vec![0usize; used_parts.len()]; qn];
    for (ri, rp) in row_parts.iter().enumerate() {
        for r in 0..qn {
            if row_canon[ri] > maxc[r][rp[r]] {
                maxc[r][rp[r]] = row_canon[ri];
            }
        }
    }
    ccodes.clear();
    log!("row representatives (canonical forms): {}  self-vector classes {}  [{:.1}s]", reps.len(), classes.len(), t0.elapsed().as_secs_f64());
    let hi = hi_arg.min(reps.len());
    // ---- 4. 再開: .ck に済んだ代表 ----
    let ckpath = format!("{}.ck", tag);
    let mut done: std::collections::HashSet<usize> = std::collections::HashSet::new();
    if let Ok(txt) = std::fs::read_to_string(&ckpath) {
        for l in txt.lines() {
            if let Some(x) = l.split_whitespace().nth(1) {
                if l.starts_with("rep ") {
                    done.insert(x.parse().unwrap());
                }
            }
        }
    }
    let mut ckf = std::fs::OpenOptions::new().create(true).append(true).open(&ckpath).unwrap();
    let mut solf = std::fs::OpenOptions::new().create(true).append(true).open(format!("{}.sol", tag)).unwrap();
    let mut tot_s = 0u64;
    let mut tot_c = 0u64;
    let mut tot_sol = 0u64;
    let mut tot_depth = vec![0u64; p_used * q + 1];
    let mut tsame = vec![lam; nk];
    tsame[0] = 0;
    let tsame_p = pack(&tsame);
    let tcross_p = pack(&vec![lam; nk]);
    for rho in lo..hi {
        if done.contains(&rho) {
            continue;
        }
        let tr = Instant::now();
        let r0 = &row_parts[rep_row[rho]];
        let mut v0 = vec![0u8; qn * nk];
        for r in 0..qn {
            for k in 0..nk {
                v0[r * nk + k] = parts1[used_parts[r0[r]]][k];
            }
        }
        let row0 = make_cand(&ctx, v0.clone());
        // ---- 候補: 行 0 と両立するラベルつきの行(標準形の番号 >= rho)----
        // r ごと・分割ごとに、単射(ブロック -> 値)のベクトルを昇順に
        let gen = |only_same: bool| -> (Vec<Cand>, Vec<Cand>, f64, usize, Instant) {
        let tph = Instant::now();
        let mut lists: Vec<Vec<Vec<(u64, u32)>>> = vec![];
        for r in 0..qn {
            let mut lr = vec![];
            for ui in 0..nup {
                if maxc[r][ui] < rho {
                    lr.push(vec![]);
                    continue;
                }
                let p = &parts1[used_parts[ui]];
                let nb = nblocks(p);
                let mut w = vec![0u64; q * nb];
                for j in 0..q {
                    let aj = row0.d[r * q + j];
                    for t in 0..nb {
                        let mut x = 0u64;
                        for u in 0..nk {
                            x |= ((aj & tbp[ui][t * nk + u]).count_ones() as u64) << (FB * u as u32);
                        }
                        w[j * nb + t] = x;
                    }
                }
                let mut out: Vec<(u64, u32)> = vec![];
                fn inj(t: usize, nb: usize, q: usize, used: u32, acc: u64, code: u32, w: &Vec<u64>, out: &mut Vec<(u64, u32)>, tc: u64, guard: u64) {
                    if ((tc | guard) - acc) & guard != guard {
                        return;
                    }
                    if t == nb {
                        out.push((acc, code));
                        return;
                    }
                    for j in 0..q {
                        if used >> j & 1 == 0 {
                            inj(t + 1, nb, q, used | 1 << j, acc + w[j * nb + t], code | (j as u32) << (3 * t), w, out, tc, guard);
                        }
                    }
                }
                inj(0, nb, q, 0, 0, 0, &w, &mut out, if only_same { tsame_p } else { tcross_p }, guard);
                out.sort();
                lr.push(out);
            }
            lists.push(lr);
        }
        let mut cs: Vec<Cand> = vec![];
        let mut cc: Vec<Cand> = vec![];
        let mut t_lists = 0.0f64;
        let mut n_tab = 0usize;
        let emit = |rp: &Vec<usize>, codes: &[u32], same: bool, cs: &mut Vec<Cand>, cc: &mut Vec<Cand>| {
            let mut v = vec![0u8; qn * nk];
            for r in 0..qn {
                let p = &parts1[used_parts[rp[r]]];
                for k in 0..nk {
                    v[r * nk + k] = ((codes[r] >> (3 * p[k] as u32)) & 7) as u8;
                }
            }
            let c = make_cand(&ctx, v);
            if same {
                cs.push(c);
            } else {
                cc.push(c);
            }
        };
        if qn == 2 {
            // r = 1 の (自己ベクトル, 共有ベクトル, 分割, 単射) を整列した表
            t_lists = tph.elapsed().as_secs_f64();
            // 自己ベクトルの類ごとに: 類 c の r=0 と 類 tself-c の r=1 を、小さな整列表で照合
            let mut n_t = 0usize;
            for (c, uis0) in &classes {
                let c2 = tself.wrapping_sub(*c);
                let uis1 = match classes_map.get(&c2) {
                    Some(&k) => &classes[k].1,
                    None => continue,
                };
                let mut tab: Vec<(u64, u32, u32)> = vec![];
                for &ui in uis1 {
                    for &(x, cd) in &lists[1][ui] {
                        tab.push((x, ui as u32, cd));
                    }
                }
                if tab.is_empty() {
                    continue;
                }
                tab.sort_unstable();
                n_t += tab.len();
                for &ui0 in uis0 {
                    for &(x0, cd0) in &lists[0][ui0] {
                        for (tgt, same) in (if only_same { vec![(tsame_p, true)] } else { vec![(tsame_p, true), (tcross_p, false)] }) {
                            if !le(x0, tgt) {
                                continue;
                            }
                            let key = tgt - x0;
                            let mut k = tab.partition_point(|e| e.0 < key);
                            while k < tab.len() && tab[k].0 == key {
                                let (ui1, cd1) = (tab[k].1, tab[k].2);
                                if let Some(cn) = row_canon_of(ui0 as u32, ui1) {
                                    if (cn as usize) >= rho {
                                        emit(&vec![ui0, ui1 as usize], &[cd0, cd1], same, &mut cs, &mut cc);
                                    }
                                }
                                k += 1;
                            }
                        }
                    }
                }
            }
            n_tab = n_t;
        }
        for (ri, rp) in row_parts.iter().enumerate() {
            if qn == 2 {
                break;
            }
            if row_canon[ri] < rho {
                continue;
            }
            // 前半・後半の和(昇順)
            let half = |rs: std::ops::Range<usize>| -> Vec<(u64, Vec<u32>)> {
                let mut cur: Vec<(u64, Vec<u32>)> = vec![(0, vec![])];
                for r in rs {
                    let mut nx = vec![];
                    for (s0, c0) in &cur {
                        for &(x, cd) in &lists[r][rp[r]] {
                            let y = s0 + x;
                            if ((tcross_p | guard) - y) & guard == guard {
                                let mut c2 = c0.clone();
                                c2.push(cd);
                                nx.push((y, c2));
                            }
                        }
                    }
                    cur = nx;
                }
                cur.sort();
                cur
            };
            if qn == 2 {
                // 速い道: 2 つの昇順リストを二本指で
                let l0 = &lists[0][rp[0]];
                let l1 = &lists[1][rp[1]];
                if l0.is_empty() || l1.is_empty() {
                    continue;
                }
                for (tgt, same) in [(tsame_p, true), (tcross_p, false)] {
                    let mut i = 0usize;
                    let mut j = l1.len() as isize - 1;
                    while i < l0.len() && j >= 0 {
                        let sm = l0[i].0 + l1[j as usize].0;
                        if sm < tgt {
                            i += 1;
                        } else if sm > tgt {
                            j -= 1;
                        } else {
                            let x1 = l0[i].0;
                            let x2 = l1[j as usize].0;
                            let mut i2 = i;
                            while i2 < l0.len() && l0[i2].0 == x1 {
                                i2 += 1;
                            }
                            let mut j2 = j;
                            while j2 >= 0 && l1[j2 as usize].0 == x2 {
                                j2 -= 1;
                            }
                            for a_ in i..i2 {
                                for b_ in (j2 + 1)..=j {
                                    emit(rp, &[l0[a_].1, l1[b_ as usize].1], same, &mut cs, &mut cc);
                                }
                            }
                            i = i2;
                            j = j2;
                        }
                    }
                }
                continue;
            }
            let (f1, f2): (Vec<(u64, Vec<u32>)>, Vec<(u64, Vec<u32>)>) = if qn == 2 {
                (
                    lists[0][rp[0]].iter().map(|&(x, c)| (x, vec![c])).collect(),
                    lists[1][rp[1]].iter().map(|&(x, c)| (x, vec![c])).collect(),
                )
            } else {
                (half(0..h1), half(h1..qn))
            };
            if f1.is_empty() || f2.is_empty() {
                continue;
            }
            for (tgt, same) in [(tsame_p, true), (tcross_p, false)] {
                // 二本指: f1 昇順、f2 降順
                let mut i = 0usize;
                let mut j = f2.len() as isize - 1;
                while i < f1.len() && j >= 0 {
                    let sm = f1[i].0 + f2[j as usize].0;
                    if sm < tgt {
                        i += 1;
                    } else if sm > tgt {
                        j -= 1;
                    } else {
                        // 同じ値の塊どうしを全部
                        let x1 = f1[i].0;
                        let x2 = f2[j as usize].0;
                        let mut i2 = i;
                        while i2 < f1.len() && f1[i2].0 == x1 {
                            i2 += 1;
                        }
                        let mut j2 = j;
                        while j2 >= 0 && f2[j2 as usize].0 == x2 {
                            j2 -= 1;
                        }
                        for a_ in i..i2 {
                            for b_ in (j2 + 1)..=j {
                                let mut codes = f1[a_].1.clone();
                                codes.extend(f2[b_ as usize].1.iter());
                                emit(rp, &codes, same, &mut cs, &mut cc);
                            }
                        }
                        i = i2;
                        j = j2;
                    }
                }
            }
        }
        (cs, cc, t_lists, n_tab, tph)
        };
        fn count5(ctx: &Ctx, cs: &Vec<Cand>, list: &[u32], need: usize) -> u64 {
            if need == 0 {
                return 1;
            }
            let mut n = 0;
            for (pos, &ci) in list.iter().enumerate() {
                if list.len() - pos < need {
                    break;
                }
                let c = &cs[ci as usize];
                let nl: Vec<u32> = list[pos + 1..].iter().copied().filter(|&x| compat(ctx, c, &cs[x as usize], true)).collect();
                n += count5(ctx, cs, &nl, need - 1);
            }
            n
        }
        // 第 A 段(安い): 同じ軌道の候補だけ作り、軌道 0 の 5 水準の配列が無ければこの代表は終わり(10 水準の配列は軌道 0 に 5 水準の配列を含む)
        let mut phase = "full";
        let (cs, cc, t_lists, n_tab, tph) = if qn == 2 && p_used >= 2 {
            let (a_, b_, c_, d_, e_) = gen(true);
            let all: Vec<u32> = (0..a_.len() as u32).collect();
            if count5(&ctx, &a_, &all, q - 1) == 0 {
                phase = "A-only";
                (a_, b_, c_, d_, e_)
            } else {
                gen(false)
            }
        } else {
            gen(false)
        };
        let t_cands = tph.elapsed().as_secs_f64();
        // ---- 5. クリーク探索 ----
        // 軌道 0: あと q-1 行(cs から番号の増える順)、軌道 o>=1: q 行ずつ(cc から)
        let need: Vec<usize> = (0..p_used).map(|o| if o == 0 { q - 1 } else { q }).collect();
        let lists: Vec<Vec<u32>> = (0..p_used)
            .map(|o| if o == 0 { (0..cs.len() as u32).collect() } else { (0..cc.len() as u32).collect() })
            .collect();
        let mut chosen: Vec<Vec<u32>> = vec![vec![]; p_used];
        let mut nsol = 0u64;
        let mut maxd = vec![0u64; p_used * q + 1];
        let mut nodes = 0u64;
        struct S<'a> {
            ctx: &'a Ctx,
            cs: &'a Vec<Cand>,
            cc: &'a Vec<Cand>,
            row0: &'a Cand,
            p_used: usize,
            p_tot: usize,
        }
        fn cand_of<'a>(s: &S<'a>, o: usize, i: u32) -> &'a Cand {
            if o == 0 { &s.cs[i as usize] } else { &s.cc[i as usize] }
        }
        fn dfs(s: &S, lists: &Vec<Vec<u32>>, need: &Vec<usize>, chosen: &mut Vec<Vec<u32>>, depth: usize, nsol: &mut u64, maxd: &mut Vec<u64>, nodes: &mut u64, solf: &mut std::fs::File) {
            *nodes += 1;
            maxd[depth] += 1;
            // 選ぶ軌道: 残り候補 - 必要数 が最小
            let mut best = usize::MAX;
            let mut bo = usize::MAX;
            for o in 0..s.p_used {
                if need[o] == 0 {
                    continue;
                }
                if lists[o].len() < need[o] {
                    return;
                }
                let sl = lists[o].len() - need[o];
                if sl < best {
                    best = sl;
                    bo = o;
                }
            }
            if bo == usize::MAX {
                *nsol += 1;
                // 配列を書いて検査
                let mut vv: Vec<Vec<u8>> = vec![s.row0.v.clone()];
                for o in 0..s.p_used {
                    for &i in &chosen[o] {
                        vv.push(cand_of(s, o, i).v.clone());
                    }
                }
                let (ok, dok) = full_check(s.ctx, &vv, s.p_used, s.p_tot);
                writeln!(solf, "# solution primal {} dual {}", ok, dok).unwrap();
                for r in &vv {
                    writeln!(solf, "{}", r.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" ")).unwrap();
                }
                solf.flush().unwrap();
                return;
            }
            let o = bo;
            let lo_ = &lists[o];
            for (pos, &ci) in lo_.iter().enumerate() {
                if lo_.len() - pos < need[o] {
                    break;
                }
                let c = cand_of(s, o, ci);
                let mut nl: Vec<Vec<u32>> = Vec::with_capacity(s.p_used);
                let mut dead = false;
                for o2 in 0..s.p_used {
                    if need[o2] == 0 && o2 != o {
                        nl.push(vec![]);
                        continue;
                    }
                    let src: &[u32] = if o2 == o { &lo_[pos + 1..] } else { &lists[o2] };
                    let same = o2 == o;
                    let f: Vec<u32> = src.iter().copied().filter(|&x| compat(s.ctx, c, cand_of(s, o2, x), same)).collect();
                    let nd = if o2 == o { need[o2] - 1 } else { need[o2] };
                    if f.len() < nd {
                        dead = true;
                        break;
                    }
                    nl.push(f);
                }
                if dead {
                    continue;
                }
                let mut nn = need.clone();
                nn[o] -= 1;
                chosen[o].push(ci);
                dfs(s, &nl, &nn, chosen, depth + 1, nsol, maxd, nodes, solf);
                chosen[o].pop();
            }
        }
        let st = S { ctx: &ctx, cs: &cs, cc: &cc, row0: &row0, p_used, p_tot };
        dfs(&st, &lists, &need, &mut chosen, 1, &mut nsol, &mut maxd, &mut nodes, &mut solf);
        // 対照: 軌道 0 だけ(q 水準)の配列の数(cs から q-1 行、互いに同じ軌道の条件)
        let mut n5 = 0u64;
        {
            fn rec5(ctx: &Ctx, cs: &Vec<Cand>, list: &[u32], need: usize, n5: &mut u64) {
                if need == 0 {
                    *n5 += 1;
                    return;
                }
                for (pos, &ci) in list.iter().enumerate() {
                    if list.len() - pos < need {
                        break;
                    }
                    let c = &cs[ci as usize];
                    let nl: Vec<u32> = list[pos + 1..].iter().copied().filter(|&x| compat(ctx, c, &cs[x as usize], true)).collect();
                    rec5(ctx, cs, &nl, need - 1, n5);
                }
            }
            let all: Vec<u32> = (0..cs.len() as u32).collect();
            rec5(&ctx, &cs, &all, q - 1, &mut n5);
        }
        // maxd[d] = 行数 d(行 0 を含む)の部分配列の数
        tot_s += cs.len() as u64;
        tot_c += cc.len() as u64;
        tot_sol += nsol;
        for d in 0..maxd.len() {
            tot_depth[d] += maxd[d];
        }
        writeln!(
            ckf,
            "rep {} same {} cross {} sols {} orbit0_arrays {} partial_by_rows {:?} nodes {} t {:.2} (lists {:.2} cands {:.2} tab {}) phase {}",
            rho, cs.len(), cc.len(), nsol, n5, &maxd[1..], nodes, tr.elapsed().as_secs_f64(), t_lists, t_cands, n_tab, phase
        )
        .unwrap();
        ckf.flush().unwrap();
    }
    log!(
        "FINAL reps {}..{} (this run, skipping done) same {} cross {} solutions {} partial_by_rows {:?} [{:.1}s]",
        lo, hi, tot_s, tot_c, tot_sol, &tot_depth[1..], t0.elapsed().as_secs_f64()
    );
}
