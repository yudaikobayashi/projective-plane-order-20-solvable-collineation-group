// Independent re-check of the Z10xZ10 (order 20) 4x4 array model.
// Written from the conditions only (notes/z10.md, section 2), not from arr25.c / rows25.py / independent/.
//
// Q = Z5^2, g = 5*x + y.  Cells are 5-subsets (25-bit masks).
// Row i (subgroup U_i):  sum_j #{a in D_ij, b in D_i'j : b-a=g}
//      = 20[g=0] + 4[g notin U_i]  (i=i'),   = 4  (i != i').
// Column j (subgroup W_j): sum_i #{a in D_ij, b in D_ij' : a-b=g}
//      = 20[g=0] + 4[g notin W_j]  (j=j'),   = 4  (j != j').
//
// Usage: z10-v2 DIR [threads]. Reads DIR/../rows-u0.txt (class numbering of arr25.c, used only to match class numbers).
// Output: DIR/results.tsv (one line per class, resumable), DIR/run.log
use std::collections::HashMap;
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

type V4 = [u64; 4];

fn gadd(g: usize, h: usize) -> usize {
    ((g / 5 + h / 5) % 5) * 5 + (g % 5 + h % 5) % 5
}
fn gneg(g: usize) -> usize {
    ((5 - g / 5) % 5) * 5 + (5 - g % 5) % 5
}
fn tmask(m: u32, t: usize) -> u32 {
    let mut r = 0u32;
    for g in 0..25 {
        if m >> g & 1 == 1 {
            r |= 1 << gadd(g, t);
        }
    }
    r
}
fn lane_add(v: &mut V4, g: usize, val: u64) {
    v[g / 8] += val << ((g % 8) * 8);
}
fn lane_get(v: &V4, g: usize) -> u64 {
    (v[g / 8] >> ((g % 8) * 8)) & 0xff
}
fn vadd(a: &V4, b: &V4) -> V4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn vsub(a: &V4, b: &V4) -> Option<V4> {
    let mut r = [0u64; 4];
    for g in 0..25 {
        let x = lane_get(a, g);
        let y = lane_get(b, g);
        if y > x {
            return None;
        }
        lane_add(&mut r, g, x - y);
    }
    Some(r)
}
// #{(a,b) in A x B : b - a = g} = |(A+g) & B|
fn cross_vec(a: u32, b: u32) -> V4 {
    let mut v = [0u64; 4];
    for g in 0..25 {
        lane_add(&mut v, g, (tmask(a, g) & b).count_ones() as u64);
    }
    v
}
fn elems(m: u32) -> Vec<usize> {
    (0..25).filter(|&g| m >> g & 1 == 1).collect()
}

const GENS: [(usize, usize); 6] = [(0, 1), (1, 0), (1, 1), (1, 2), (1, 3), (1, 4)];

fn sub_mask(k: usize) -> u32 {
    let (a, b) = GENS[k];
    let mut m = 0u32;
    for t in 0..5 {
        m |= 1 << (((a * t) % 5) * 5 + (b * t) % 5);
    }
    m
}
fn row_target(k: usize) -> V4 {
    let s = sub_mask(k);
    let mut v = [0u64; 4];
    for g in 0..25 {
        let val = if g == 0 { 20 } else if s >> g & 1 == 1 { 0 } else { 4 };
        lane_add(&mut v, g, val);
    }
    v
}
fn all4() -> V4 {
    let mut v = [0u64; 4];
    for g in 0..25 {
        lane_add(&mut v, g, 4);
    }
    v
}

struct VData {
    trans: Vec<u32>,
    idx: HashMap<u32, usize>,
    tr: Vec<[usize; 25]>,   // tr[i][t] = index of trans[i] + t
    class_rep: Vec<usize>,  // trans index of canonical (min-mask) translate
    members: Vec<Vec<usize>>, // distinct translates of the class rep (25, or 5 for cosets of another subgroup)
    class_of: Vec<usize>,
    tuples: Vec<[usize; 4]>, // ordered class tuples satisfying the row condition
}

fn build_v(k: usize) -> VData {
    let s = sub_mask(k);
    // cosets of V
    let mut cosets: Vec<u32> = vec![];
    for g in 0..25 {
        let c = tmask(s, g);
        if !cosets.contains(&c) {
            cosets.push(c);
        }
    }
    assert_eq!(cosets.len(), 5);
    let ce: Vec<Vec<usize>> = cosets.iter().map(|&c| elems(c)).collect();
    let mut trans = vec![];
    for n in 0..3125usize {
        let mut m = 0u32;
        let mut r = n;
        for c in 0..5 {
            m |= 1 << ce[c][r % 5];
            r /= 5;
        }
        trans.push(m);
    }
    let mut idx = HashMap::new();
    for (i, &m) in trans.iter().enumerate() {
        idx.insert(m, i);
    }
    assert_eq!(idx.len(), 3125);
    let tr: Vec<[usize; 25]> = trans
        .iter()
        .map(|&m| {
            let mut a = [0usize; 25];
            for t in 0..25 {
                a[t] = idx[&tmask(m, t)];
            }
            a
        })
        .collect();
    let mut class_rep = vec![];
    let mut class_of = vec![usize::MAX; 3125];
    let mut repmap: HashMap<u32, usize> = HashMap::new();
    for i in 0..3125 {
        let mn = (0..25).map(|t| trans[tr[i][t]]).min().unwrap();
        let c = *repmap.entry(mn).or_insert_with(|| {
            class_rep.push(idx[&mn]);
            class_rep.len() - 1
        });
        class_of[i] = c;
    }
    // cosets of the 5 other subgroups are transversals fixed by 5 translations: 124 + 5 classes
    assert_eq!(class_rep.len(), 129);
    let members: Vec<Vec<usize>> = class_rep.iter().map(|&i| { let mut v: Vec<usize> = (0..25).map(|t| tr[i][t]).collect(); v.sort(); v.dedup(); v }).collect();
    let nc = class_rep.len();
    let diff: Vec<V4> = class_rep.iter().map(|&i| cross_vec(trans[i], trans[i])).collect();
    let target = row_target(k);
    let mut pairs: HashMap<V4, Vec<(usize, usize)>> = HashMap::new();
    for c1 in 0..nc {
        for c2 in 0..nc {
            pairs.entry(vadd(&diff[c1], &diff[c2])).or_default().push((c1, c2));
        }
    }
    let mut tuples = vec![];
    for c3 in 0..nc {
        for c4 in 0..nc {
            if let Some(need) = vsub(&target, &vadd(&diff[c3], &diff[c4])) {
                if let Some(l) = pairs.get(&need) {
                    for &(c1, c2) in l {
                        tuples.push([c1, c2, c3, c4]);
                    }
                }
            }
        }
    }
    VData { trans, idx, tr, class_rep, members, class_of, tuples }
}

// --- orbits of row-1 class tuples (U_0 = <(0,1)>) under S4 x Stab_GL(U_0) ---
fn mats() -> Vec<[usize; 4]> {
    let mut v = vec![];
    for a in 1..5 {
        for c in 0..5 {
            for d in 1..5 {
                v.push([a, 0, c, d]);
            }
        }
    }
    v
}
fn apply_mat(m: &[usize; 4], mask: u32) -> u32 {
    let mut r = 0u32;
    for g in elems(mask) {
        let (x, y) = (g / 5, g % 5);
        let nx = (m[0] * x + m[1] * y) % 5;
        let ny = (m[2] * x + m[3] * y) % 5;
        r |= 1 << (nx * 5 + ny);
    }
    r
}

struct Cand {
    k: usize,
    cells: [u32; 4],
}

fn compatible(a: &[u32; 4], b: &[u32; 4], target: &V4) -> bool {
    // rows: sum_j |(a_j+g) & b_j| == 4 for all g
    let mut v = [0u64; 4];
    for j in 0..4 {
        v = vadd(&v, &cross_vec(a[j], b[j]));
    }
    v == *target
}

fn column_failures(rows: &[[u32; 4]; 4]) -> (usize, usize) {
    // returns (#failing diagonal column conditions, #failing ordered off-diagonal pairs)
    let a4 = all4();
    let targets: Vec<V4> = (0..6).map(row_target).collect();
    let mut fd = 0;
    let mut fo = 0;
    for j in 0..4 {
        for jp in 0..4 {
            // sum_i #{a in D_ij, b in D_ij' : a - b = g} = |(D_ij' + g) & D_ij|
            let mut v = [0u64; 4];
            for i in 0..4 {
                v = vadd(&v, &cross_vec(rows[i][jp], rows[i][j]));
            }
            if j == jp {
                if !targets.iter().any(|t| *t == v) {
                    fd += 1;
                }
            } else if v != a4 {
                fo += 1;
            }
        }
    }
    (fd, fo)
}

fn main() {
    let dir = std::env::args().nth(1).expect("dir");
    let threads: usize = std::env::args().nth(2).map(|s| s.parse().unwrap()).unwrap_or(4);
    let logp = format!("{}/run.log", dir);
    let log = Arc::new(Mutex::new(
        std::fs::OpenOptions::new().create(true).append(true).open(&logp).unwrap(),
    ));
    macro_rules! say { ($($t:tt)*) => {{ let s = format!($($t)*); println!("{}", s); let mut f = log.lock().unwrap(); writeln!(f, "{}", s).unwrap(); f.flush().unwrap(); }} }

    let vd: Vec<VData> = (0..6).map(build_v).collect();
    for k in 0..6 {
        let nr: usize = vd[k].tuples.iter().map(|t| t.iter().map(|&c| vd[k].members[c].len() / 5).product::<usize>()).sum();
        say!("V{} : valid ordered class tuples {}  -> normalized rows (each cell contains 0) {}", k, vd[k].tuples.len(), nr);
    }
    // orbits for V0
    let v0 = &vd[0];
    let ms = mats();
    assert_eq!(ms.len(), 80);
    let canon_cell = |m: u32| -> usize { v0.class_of[v0.idx[&m]] };
    let cimg: Vec<Vec<usize>> = ms
        .iter()
        .map(|mm| (0..v0.class_rep.len()).map(|c| canon_cell(apply_mat(mm, v0.trans[v0.class_rep[c]]))).collect())
        .collect();
    let key_of = |t: &[usize; 4]| -> [usize; 4] {
        let mut best = [usize::MAX; 4];
        for im in &cimg {
            let mut s = [im[t[0]], im[t[1]], im[t[2]], im[t[3]]];
            s.sort();
            if s < best {
                best = s;
            }
        }
        best
    };
    let mut orbit: HashMap<[usize; 4], (usize, [usize; 4])> = HashMap::new();
    for t in &v0.tuples {
        let w: usize = t.iter().map(|&c| v0.members[c].len() / 5).product();
        let e = orbit.entry(key_of(t)).or_insert((0, *t));
        e.0 += w;
    }
    let mut keys: Vec<[usize; 4]> = orbit.keys().cloned().collect();
    keys.sort();
    let tot: usize = orbit.values().map(|x| x.0).sum();
    say!("orbits: {}  (sum of orbit sizes in normalized rows {})", keys.len(), tot);

    // map the reps in rows_u0.txt (cell n -> {(x, digit_x(n))}) to my orbits
    let rows_txt = std::fs::read_to_string(format!("{}/../rows-u0.txt", dir)).unwrap();
    let mut their: HashMap<[usize; 4], (usize, usize, [u32; 4])> = HashMap::new(); // key -> (class no, orbit size, cells)
    for line in rows_txt.lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        if w.len() < 9 { continue; }
        let cno: usize = w[1].parse().unwrap();
        let osz: usize = w[3].parse().unwrap();
        let mut cells = [0u32; 4];
        let mut t = [0usize; 4];
        for j in 0..4 {
            let mut n: usize = w[5 + j].parse().unwrap();
            let mut m = 0u32;
            for x in 0..5 {
                m |= 1 << (x * 5 + n % 5);
                n /= 5;
            }
            cells[j] = m;
            t[j] = canon_cell(m);
        }
        let mut v = [0u64; 4];
        for j in 0..4 { v = vadd(&v, &cross_vec(cells[j], cells[j])); }
        assert!(v == row_target(0), "their rep {} fails row condition", cno);
        let key = key_of(&t);
        assert!(!their.contains_key(&key), "two of their reps in one orbit");
        their.insert(key, (cno, osz, cells));
    }
    let mut mism = 0;
    for k in &keys {
        match their.get(k) {
            Some(&(_, osz, _)) => if osz != orbit[k].0 { mism += 1; },
            None => mism += 1,
        }
    }
    say!("their reps: {}  matched to my orbits with orbit-size mismatches/missing: {}", their.len(), mism);

    // resume
    let resp = format!("{}/results.tsv", dir);
    let done: Vec<usize> = std::fs::read_to_string(&resp)
        .unwrap_or_default()
        .lines()
        .filter_map(|l| l.split('\t').next().and_then(|s| s.parse().ok()))
        .collect();
    let mut todo: Vec<([usize; 4], usize)> = vec![];
    for k in &keys {
        let cno = their[k].0;
        if !done.contains(&cno) {
            todo.push((*k, cno));
        }
    }
    todo.sort_by_key(|x| x.1);
    say!("classes to do: {}", todo.len());
    let todo = Arc::new(todo);
    let next = Arc::new(AtomicUsize::new(0));
    let vd = Arc::new(vd);
    let orbit = Arc::new(orbit);
    let out = Arc::new(Mutex::new(
        std::fs::OpenOptions::new().create(true).append(true).open(&resp).unwrap(),
    ));
    let mut hs = vec![];
    for _ in 0..threads {
        let (todo, next, vd, orbit, out, log) = (todo.clone(), next.clone(), vd.clone(), orbit.clone(), out.clone(), log.clone());
        hs.push(std::thread::spawn(move || {
            let a4 = all4();
            loop {
                let w = next.fetch_add(1, Ordering::SeqCst);
                if w >= todo.len() { break; }
                let (key, cno) = todo[w];
                let (osz, t1) = orbit[&key];
                let v0 = &vd[0];
                let row1: [u32; 4] = [0, 1, 2, 3].map(|j| v0.trans[v0.class_rep[t1[j]]]);
                // candidates for row 2 (normalized: cell 1 = class rep exactly)
                let mut cands: Vec<Cand> = vec![];
                let mut seen: std::collections::HashSet<[u32; 4]> = std::collections::HashSet::new();
                let mut per_k = [0usize; 6];
                for k in 0..6 {
                    let v = &vd[k];
                    let x: Vec<Vec<V4>> = (0..4).map(|j| v.trans.iter().map(|&m| cross_vec(row1[j], m)).collect()).collect();
                    // split columns {1,4} | {2,3}; group tuples by (c2,c3)
                    let mut tl = v.tuples.clone();
                    tl.sort_by_key(|t| (t[1], t[2]));
                    let mut s = 0;
                    while s < tl.len() {
                        let (c2, c3) = (tl[s][1], tl[s][2]);
                        let mut e = s;
                        while e < tl.len() && tl[e][1] == c2 && tl[e][2] == c3 { e += 1; }
                        let r2 = v.class_rep[c2];
                        let r3 = v.class_rep[c3];
                        let mut right: HashMap<V4, Vec<(usize, usize)>> = HashMap::new();
                        for t2 in 0..25 {
                            for t3 in 0..25 {
                                right.entry(vadd(&x[1][v.tr[r2][t2]], &x[2][v.tr[r3][t3]])).or_default().push((t2, t3));
                            }
                        }
                        for tu in &tl[s..e] {
                            let r1 = v.class_rep[tu[0]];
                            let r4 = v.class_rep[tu[3]];
                            for t4 in 0..25 {
                                let i4 = v.tr[r4][t4];
                                if let Some(need) = vsub(&a4, &vadd(&x[0][r1], &x[3][i4])) {
                                    if let Some(l) = right.get(&need) {
                                        for &(t2, t3) in l {
                                            // one representative per translation orbit of the whole row
                                            // (t over 0..25 repeats cells of the 5-member classes; dedup here)
                                            let cells = [v.trans[r1], v.trans[v.tr[r2][t2]], v.trans[v.tr[r3][t3]], v.trans[i4]];
                                            let canon = (0..25).map(|t| cells.map(|m| tmask(m, t))).min().unwrap();
                                            if seen.insert(canon) {
                                                cands.push(Cand { k, cells: canon });
                                                per_k[k] += 1;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        s = e;
                    }
                }
                // sanity: each candidate re-checked directly
                for c in &cands {
                    let mut sv = [0u64; 4];
                    for j in 0..4 { sv = vadd(&sv, &cross_vec(c.cells[j], c.cells[j])); }
                    assert!(sv == row_target(c.k));
                    assert!(compatible(&row1, &c.cells, &a4));
                }
                let n = cands.len();
                let mut adj = vec![vec![false; n]; n];
                let mut npairs = 0usize;
                for a in 0..n {
                    for b in a + 1..n {
                        if compatible(&cands[a].cells, &cands[b].cells, &a4) {
                            adj[a][b] = true;
                            adj[b][a] = true;
                            npairs += 1;
                        }
                    }
                }
                // triangles -> 4-row arrays; column conditions
                let mut ntri = 0usize;
                let mut ncolok = 0usize;
                let mut minfail = usize::MAX;
                let mut ktypes: HashMap<[usize; 4], usize> = HashMap::new();
                let mut n4clq = 0usize;
                for a in 0..n {
                    for b in a + 1..n {
                        if !adj[a][b] { continue; }
                        for c in b + 1..n {
                            if adj[a][c] && adj[b][c] {
                                ntri += 1;
                                let mut ks = [0, cands[a].k, cands[b].k, cands[c].k];
                                ks.sort();
                                *ktypes.entry(ks).or_default() += 1;
                                let rows = [row1, cands[a].cells, cands[b].cells, cands[c].cells];
                                let (fd, fo) = column_failures(&rows);
                                if fd + fo == 0 { ncolok += 1; }
                                minfail = minfail.min(fd + fo);
                                for d in c + 1..n {
                                    if adj[a][d] && adj[b][d] && adj[c][d] { n4clq += 1; }
                                }
                            }
                        }
                    }
                }
                let mut kt: Vec<String> = ktypes.iter().map(|(k, v)| format!("{:?}x{}", k, v)).collect();
                kt.sort();
                let line = format!(
                    "{}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    cno, osz, per_k.map(|x| x * 25), n * 25, npairs * 625, ntri, n4clq, ncolok,
                    if minfail == usize::MAX { "-".to_string() } else { minfail.to_string() },
                    kt.join(",")
                );
                {
                    let mut f = out.lock().unwrap();
                    writeln!(f, "{}", line).unwrap();
                    f.flush().unwrap();
                }
                let mut f = log.lock().unwrap();
                writeln!(f, "class {} done: cands {} pairs {} tri {}", cno, n * 25, npairs * 625, ntri).unwrap();
                f.flush().unwrap();
            }
        }));
    }
    for h in hs { h.join().unwrap(); }
    say!("all done");
}
