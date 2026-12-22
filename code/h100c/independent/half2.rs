// Independent recheck of the two-row ("half") array, 2026-12-23.
// Works directly in H (no quotient by <z>). Row 1 = relative difference family of H rel. W
// (left differences a^-1 b), blocks normalised by left translation per column.
// Row 2 given row 1 = exact cover (cross condition + transversal condition), then the
// self condition of row 2 is enforced during the search.
//
// usage: half2 <casefile> <outprefix> [threads] [dump]
// casefile: "N nplane" / N rows of mult table / one line with the elements of W.
use std::fs;
use std::io::Write;
use std::sync::{Arc, Mutex};
use std::thread;

#[cfg(windows)]
#[link(name = "kernel32")]
extern "system" {
    fn GetCurrentProcess() -> isize;
    fn SetPriorityClass(h: isize, c: u32) -> i32;
}
fn set_idle() {
    #[cfg(windows)]
    unsafe {
        SetPriorityClass(GetCurrentProcess(), 0x40);
    }
}

#[derive(Clone)]
struct G {
    nn: usize,
    plane: usize,
    mul: Vec<Vec<usize>>,
    inv: Vec<usize>,
    inw: Vec<bool>,
    coset: Vec<usize>,
    t: usize,
    wsize: usize,
}

fn load(path: &str) -> G {
    let s = fs::read_to_string(path).expect("read case");
    let mut it = s.split_whitespace().map(|x| x.parse::<usize>().unwrap());
    let nn = it.next().unwrap();
    let plane = it.next().unwrap();
    let mut mul = vec![vec![0usize; nn]; nn];
    for i in 0..nn {
        for j in 0..nn {
            mul[i][j] = it.next().unwrap();
        }
    }
    let wl: Vec<usize> = it.collect();
    let mut inw = vec![false; nn];
    for &w in &wl {
        inw[w] = true;
    }
    // identity must be 0
    for x in 0..nn {
        assert!(mul[0][x] == x && mul[x][0] == x);
    }
    // associativity (full)
    for a in 0..nn {
        for b in 0..nn {
            let ab = mul[a][b];
            for c in 0..nn {
                assert!(mul[ab][c] == mul[a][mul[b][c]], "not associative");
            }
        }
    }
    let mut inv = vec![0; nn];
    for x in 0..nn {
        inv[x] = (0..nn).find(|&y| mul[x][y] == 0).unwrap();
    }
    // W subgroup check
    for &a in &wl {
        for &b in &wl {
            assert!(inw[mul[a][b]], "W not closed");
        }
    }
    assert!(inw[0]);
    // left cosets xW
    let mut coset = vec![usize::MAX; nn];
    let mut t = 0;
    for x in 0..nn {
        if coset[x] == usize::MAX {
            for &w in &wl {
                coset[mul[x][w]] = t;
            }
            t += 1;
        }
    }
    assert!(t * wl.len() == nn);
    G { nn, plane, mul, inv, inw, coset, t, wsize: wl.len() }
}

// ---------- verification of a full two-row array, straight from the definitions ----------
fn verify(g: &G, d: &[Vec<Vec<usize>>; 2]) -> bool {
    let c = d[0].len();
    for i in 0..2 {
        for i2 in 0..2 {
            let mut coef = vec![0i64; g.nn];
            for j in 0..c {
                for &a in &d[i][j] {
                    for &b in &d[i2][j] {
                        coef[g.mul[g.inv[a]][b]] += 1;
                    }
                }
            }
            for x in 0..g.nn {
                let want = if g.inw[x] {
                    if x == 0 && i == i2 { g.plane as i64 } else { 0 }
                } else {
                    1
                };
                if coef[x] != want {
                    return false;
                }
            }
        }
    }
    for j in 0..c {
        let mut seen = vec![false; g.t];
        let mut cnt = 0;
        for i in 0..2 {
            for &a in &d[i][j] {
                if seen[g.coset[a]] {
                    return false;
                }
                seen[g.coset[a]] = true;
                cnt += 1;
            }
        }
        if cnt != g.t {
            return false;
        }
    }
    true
}

// ---------------- row 2 by exact cover ----------------
type B4 = [u64; 4];
fn setb(b: &mut B4, i: usize) {
    b[i >> 6] |= 1u64 << (i & 63);
}
fn getb(b: &B4, i: usize) -> bool {
    (b[i >> 6] >> (i & 63)) & 1 == 1
}
fn disj(a: &B4, b: &B4) -> bool {
    (a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2]) | (a[3] & b[3]) == 0
}
fn or(a: &mut B4, b: &B4) {
    for k in 0..4 {
        a[k] |= b[k];
    }
}
fn xor(a: &mut B4, b: &B4) {
    for k in 0..4 {
        a[k] ^= b[k];
    }
}

struct Opt {
    col: usize,
    b: usize,
    bits: B4,
}

struct Row2<'a> {
    g: &'a G,
    opts: Vec<Opt>,
    items: Vec<usize>,
    item_opts: Vec<Vec<usize>>, // indexed by item id
    self_mode: bool,
    cap: u64,
    node_cap: u64,
    count: u64,
    nodes: u64,
    chosen: Vec<Vec<usize>>,
    mask2: u128,
    sols: Vec<Vec<Vec<usize>>>,
    keep: bool,
}

impl<'a> Row2<'a> {
    fn new(g: &'a G, row1: &Vec<Vec<usize>>, self_mode: bool, cap: u64, keep: bool, cross: bool, trans: bool) -> Row2<'a> {
        let c = row1.len();
        let nn = g.nn;
        let mut opts = Vec::new();
        let mut items = Vec::new();
        for x in 0..nn {
            if cross && !g.inw[x] {
                items.push(x);
            }
        }
        for j in 0..c {
            let mut hit = vec![false; g.t];
            for &a in &row1[j] {
                hit[g.coset[a]] = true;
            }
            for k in 0..g.t {
                if trans && !hit[k] {
                    items.push(nn + j * g.t + k);
                }
            }
            for b in 0..nn {
                if hit[g.coset[b]] {
                    continue;
                }
                if row1[j].is_empty() && g.coset[b] == g.coset[0] && b != 0 {
                    continue; // normalise an otherwise free column: D2j contains e
                }
                let mut bits = [0u64; 4];
                for &a in &row1[j] {
                    let d = g.mul[g.inv[a]][b];
                    assert!(!g.inw[d]);
                    if cross {
                        setb(&mut bits, d);
                    }
                }
                if trans {
                    setb(&mut bits, nn + j * g.t + g.coset[b]);
                }
                opts.push(Opt { col: j, b, bits });
            }
        }
        let nid = nn + c * g.t;
        assert!(nid <= 256);
        let mut item_opts = vec![Vec::new(); nid];
        for (oi, o) in opts.iter().enumerate() {
            for id in 0..nid {
                if getb(&o.bits, id) {
                    item_opts[id].push(oi);
                }
            }
        }
        Row2 { g, opts, items, item_opts, self_mode, cap, node_cap: u64::MAX, count: 0, nodes: 0, chosen: vec![Vec::new(); c], mask2: 0, sols: Vec::new(), keep }
    }

    fn self_ok(&self, o: &Opt) -> Option<u128> {
        // new row-2 differences in column o.col; returns the added mask
        let g = self.g;
        let mut add: u128 = 0;
        for &y in &self.chosen[o.col] {
            let d1 = g.mul[g.inv[y]][o.b];
            let d2 = g.inv[d1];
            if g.inw[d1] {
                return None;
            }
            let m1 = 1u128 << d1;
            let m2 = 1u128 << d2;
            if (self.mask2 | add) & m1 != 0 {
                return None;
            }
            add |= m1;
            if (self.mask2 | add) & m2 != 0 {
                return None;
            }
            add |= m2;
        }
        Some(add)
    }

    fn search(&mut self, covered: &mut B4) {
        if self.count >= self.cap || self.nodes >= self.node_cap {
            return;
        }
        self.nodes += 1;
        // choose item with fewest compatible options
        let mut best = usize::MAX;
        let mut bestc = usize::MAX;
        for &it in &self.items {
            if getb(covered, it) {
                continue;
            }
            let mut cnt = 0;
            for &oi in &self.item_opts[it] {
                let o = &self.opts[oi];
                if disj(&o.bits, covered) && (!self.self_mode || self.self_ok(o).is_some()) {
                    cnt += 1;
                }
            }
            if cnt < bestc {
                bestc = cnt;
                best = it;
                if cnt == 0 {
                    break;
                }
            }
        }
        if best == usize::MAX {
            // all covered: a solution of row 2
            self.count += 1;
            if self.keep {
                self.sols.push(self.chosen.clone());
            }
            return;
        }
        if bestc == 0 {
            return;
        }
        let list = self.item_opts[best].clone();
        for oi in list {
            let (ok, add) = {
                let o = &self.opts[oi];
                if !disj(&o.bits, covered) {
                    (false, 0)
                } else if self.self_mode {
                    match self.self_ok(o) {
                        Some(a) => (true, a),
                        None => (false, 0),
                    }
                } else {
                    (true, 0)
                }
            };
            if !ok {
                continue;
            }
            let bits = self.opts[oi].bits;
            let col = self.opts[oi].col;
            let b = self.opts[oi].b;
            or(covered, &bits);
            self.mask2 |= add;
            self.chosen[col].push(b);
            self.search(covered);
            self.chosen[col].pop();
            self.mask2 ^= add;
            xor(covered, &bits);
            if self.count >= self.cap {
                return;
            }
        }
    }
}

// ---------------- row 1 enumeration ----------------
struct Stats {
    rows: u64,
    rows_cross: u64, // rows 1 having >=1 row 2 with cross+transversal (capped search)
    cross_sols: u64, // capped sum
    rows_r1: u64, // rows 1 having a row 2 with transversal + self condition (no cross)
    sols_r1: u64,
    rows_r2: u64, // rows 1 having a row 2 with the cross condition only (no transversal)
    sols_r2: u64,
    r1lim: u64,
    r2lim: u64,
    full: u64,       // number of complete half arrays found
    nodes2: u64,
    dump: Vec<String>,
}

struct Ctx<'a> {
    g: &'a G,
    sizes: Vec<usize>,
    full_w_mask: u128,
    st: Stats,
    keep: bool,
    relax_cap: u64,
    rows_only: bool,
}

fn canonical(g: &G, b: &Vec<usize>) -> bool {
    // b sorted, b[0]=0; canonical iff b <= sorted(x^-1 b) for every x in b
    for &x in b.iter().skip(1) {
        let mut tr: Vec<usize> = b.iter().map(|&y| g.mul[g.inv[x]][y]).collect();
        tr.sort();
        if tr < *b {
            return false;
        }
    }
    true
}

impl<'a> Ctx<'a> {
    fn on_row(&mut self, row: &Vec<Vec<usize>>) {
        self.st.rows += 1;
        if self.rows_only {
            self.st.dump.push(format!("{:?}", row));
            return;
        }
        // relaxed: cross + transversal only (capped)
        if self.relax_cap > 0 {
            for (mode, sm, cr, tr) in [(1, true, false, true), (2, false, true, false)] {
                let mut r = Row2::new(self.g, row, sm, self.relax_cap, false, cr, tr);
                r.node_cap = 200000;
                let mut cov = [0u64; 4];
                r.search(&mut cov);
                if r.nodes >= r.node_cap && r.count == 0 {
                    if mode == 1 { self.st.r1lim += 1; } else { self.st.r2lim += 1; }
                }
                if mode == 1 {
                    self.st.rows_r1 += (r.count > 0) as u64;
                    self.st.sols_r1 += r.count;
                } else {
                    self.st.rows_r2 += (r.count > 0) as u64;
                    self.st.sols_r2 += r.count;
                }
                self.st.nodes2 += r.nodes;
            }
            let mut r = Row2::new(self.g, row, false, self.relax_cap, false, true, true);
            let mut cov = [0u64; 4];
            r.search(&mut cov);
            if r.count > 0 {
                self.st.rows_cross += 1;
            }
            self.st.cross_sols += r.count;
            self.st.nodes2 += r.nodes;
        }
        let mut r = Row2::new(self.g, row, true, u64::MAX, true, true, true);
        let mut cov = [0u64; 4];
        r.search(&mut cov);
        self.st.nodes2 += r.nodes;
        for s in &r.sols {
            let arr = [row.clone(), s.clone()];
            assert!(verify(self.g, &arr), "found array fails verification");
            self.st.full += 1;
            if self.keep {
                self.st.dump.push(format!("{:?} | {:?}", row, s));
            }
        }
    }

    fn rec(&mut self, row: &mut Vec<Vec<usize>>, j: usize, mask: u128) {
        if j == self.sizes.len() {
            assert!(mask == self.full_w_mask, "differences not exact");
            let r = row.clone();
            self.on_row(&r);
            return;
        }
        let k = self.sizes[j];
        if k == 0 {
            row.push(Vec::new());
            self.rec(row, j + 1, mask);
            row.pop();
            return;
        }
        let mut blk = vec![0usize];
        self.grow(row, j, k, &mut blk, mask, 1);
    }

    fn grow(&mut self, row: &mut Vec<Vec<usize>>, j: usize, k: usize, blk: &mut Vec<usize>, mask: u128, from: usize) {
        if blk.len() == k {
            if !canonical(self.g, blk) {
                return;
            }
            row.push(blk.clone());
            self.rec(row, j + 1, mask);
            row.pop();
            return;
        }
        let g = self.g;
        for x in from..g.nn {
            if let Some(m) = add_elem(g, blk, x, mask) {
                blk.push(x);
                self.grow(row, j, k, blk, m, x + 1);
                blk.pop();
            }
        }
    }
}

fn add_elem(g: &G, blk: &Vec<usize>, x: usize, mask: u128) -> Option<u128> {
    let mut m = mask;
    for &y in blk.iter() {
        let d1 = g.mul[g.inv[y]][x];
        if g.inw[d1] {
            return None;
        }
        let d2 = g.inv[d1];
        if m & (1u128 << d1) != 0 {
            return None;
        }
        m |= 1u128 << d1;
        if m & (1u128 << d2) != 0 {
            return None;
        }
        m |= 1u128 << d2;
    }
    Some(m)
}

fn size_patterns(n: usize, c: usize, sq: usize, maxk: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    fn go(rem: usize, remsq: usize, left: usize, maxk: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if left == 0 {
            if rem == 0 && remsq == 0 {
                out.push(cur.clone());
            }
            return;
        }
        for k in (0..=maxk.min(rem)).rev() {
            if k * k > remsq {
                continue;
            }
            cur.push(k);
            go(rem - k, remsq - k * k, left - 1, k, cur, out);
            cur.pop();
        }
    }
    go(n, sq, c, maxk, &mut Vec::new(), &mut out);
    out
}

fn main() {
    set_idle();
    let args: Vec<String> = std::env::args().collect();
    let g = load(&args[1]);
    let prefix = args[2].clone();
    let threads: usize = if args.len() > 3 { args[3].parse().unwrap() } else { 4 };
    let keep = args.len() > 4 && (args[4] == "dump" || args[4] == "rows" || args[4] == "rowsrev");
    let rows_only = args.len() > 4 && (args[4] == "rows" || args[4] == "rowsrev");
    let rev = args.len() > 4 && args[4] == "rowsrev";
    let relax_cap: u64 = 1000;
    assert!(g.nn <= 128);
    let n = g.plane;
    assert!(n % g.wsize == 0);
    let rows = n / g.wsize;
    assert!(rows == 2, "this program handles exactly two W-orbits on m0");
    assert!((n * n) % g.nn == 0);
    let c = n * n / g.nn;
    let sq = n + g.nn - g.wsize;
    let mut pats = size_patterns(n, c, sq, g.t);
    if rev {
        for p in pats.iter_mut() {
            p.sort();
            while p[0] == 0 {
                p.remove(0);
                p.push(0);
            }
        }
    }
    let mut full_w_mask: u128 = 0;
    for x in 0..g.nn {
        if !g.inw[x] {
            full_w_mask |= 1u128 << x;
        }
    }
    let mut summary = format!("case {} N={} n={} |W|={} t={} columns={} patterns={:?}\n", args[1], g.nn, n, g.wsize, g.t, c, pats);
    let mut tot_full = 0u64;
    for (pi, pat) in pats.iter().enumerate() {
        // chunks: second element of block 0 (block 0 has size >= 2 here) — resumable
        let prog = format!("{}_p{}.progress", prefix, pi);
        let done_txt = fs::read_to_string(&prog).unwrap_or_default();
        let mut done = std::collections::HashSet::new();
        for l in done_txt.lines() {
            let f: Vec<&str> = l.split_whitespace().collect();
            if f.len() > 1 && f[0] == "chunk" {
                done.insert(f[1].parse::<usize>().unwrap());
            }
        }
        let chunks: Vec<usize> = if pat[0] >= 2 { (1..g.nn).collect() } else { vec![0] };
        let todo: Vec<usize> = chunks.iter().cloned().filter(|x| !done.contains(x)).collect();
        let queue = Arc::new(Mutex::new(todo));
        let file = Arc::new(Mutex::new(fs::OpenOptions::new().create(true).append(true).open(&prog).unwrap()));
        let mut hs = Vec::new();
        for _ in 0..threads {
            let q = queue.clone();
            let f = file.clone();
            let g2 = g.clone();
            let pat2 = pat.clone();
            let prefix2 = prefix.clone();
            hs.push(thread::spawn(move || loop {
                let ch = {
                    let mut qq = q.lock().unwrap();
                    if qq.is_empty() {
                        break;
                    }
                    qq.remove(0)
                };
                let mut ctx = Ctx { g: &g2, sizes: pat2.clone(), full_w_mask, st: Stats { rows: 0, rows_cross: 0, cross_sols: 0, rows_r1: 0, sols_r1: 0, rows_r2: 0, sols_r2: 0, r1lim: 0, r2lim: 0, full: 0, nodes2: 0, dump: Vec::new() }, keep, relax_cap, rows_only };
                let mut row: Vec<Vec<usize>> = Vec::new();
                if pat2[0] >= 2 {
                    if let Some(m) = add_elem(&g2, &vec![0], ch, 0) {
                        let mut blk = vec![0, ch];
                        let k = pat2[0];
                        ctx.grow(&mut row, 0, k, &mut blk, m, ch + 1);
                    }
                } else {
                    ctx.rec(&mut row, 0, 0);
                }
                if keep && !ctx.st.dump.is_empty() {
                    let mut df = fs::OpenOptions::new().create(true).append(true).open(format!("{}.{}", prefix2, if rows_only { "rows" } else { "sols" })).unwrap();
                    for l in &ctx.st.dump {
                        writeln!(df, "{}", l).unwrap();
                    }
                }
                let mut ff = f.lock().unwrap();
                writeln!(ff, "chunk {} rows {} rows_with_cross {} cross_sols_capped {} full {} nodes2 {} r1rows {} r1sols {} r2rows {} r2sols {} r1lim {} r2lim {}", ch, ctx.st.rows, ctx.st.rows_cross, ctx.st.cross_sols, ctx.st.full, ctx.st.nodes2, ctx.st.rows_r1, ctx.st.sols_r1, ctx.st.rows_r2, ctx.st.sols_r2, ctx.st.r1lim, ctx.st.r2lim).unwrap();
                ff.flush().unwrap();
            }));
        }
        for h in hs {
            h.join().unwrap();
        }
        // total from progress file
        let txt = fs::read_to_string(&prog).unwrap();
        let (mut r, mut rc, mut cs, mut fu) = (0u64, 0u64, 0u64, 0u64);
        let (mut r1r, mut r1s, mut r2r, mut r2s) = (0u64, 0u64, 0u64, 0u64);
        let (mut l1, mut l2) = (0u64, 0u64);
        let mut seen = std::collections::HashSet::new();
        for l in txt.lines() {
            let f: Vec<&str> = l.split_whitespace().collect();
            if f.len() < 24 || f[0] != "chunk" {
                continue;
            }
            if !seen.insert(f[1].to_string()) {
                continue;
            }
            r += f[3].parse::<u64>().unwrap();
            rc += f[5].parse::<u64>().unwrap();
            cs += f[7].parse::<u64>().unwrap();
            fu += f[9].parse::<u64>().unwrap();
            r1r += f[13].parse::<u64>().unwrap();
            r1s += f[15].parse::<u64>().unwrap();
            r2r += f[17].parse::<u64>().unwrap();
            r2s += f[19].parse::<u64>().unwrap();
            l1 += f[21].parse::<u64>().unwrap();
            l2 += f[23].parse::<u64>().unwrap();
        }
        assert!(seen.len() == chunks.len(), "missing chunks");
        tot_full += fu;
        summary += &format!("pattern {:?}: rows1 {} | cross+transversal: rows1 with a row2 {}, row2s {} | transversal+self (no cross): {} , {} | cross only: {} , {} | (capped {} per row1; relaxed searches stopped at 2e5 nodes without decision: {} / {}) | half_arrays {}\n", pat, r, rc, cs, r1r, r1s, r2r, r2s, relax_cap, l1, l2, fu);
    }
    summary += &format!("TOTAL half arrays: {}\n", tot_full);
    print!("{}", summary);
    fs::write(format!("{}.result", prefix), summary).unwrap();
}
