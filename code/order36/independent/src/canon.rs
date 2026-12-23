// Canonical form of an r x r integer matrix under
//   row permutations inside row blocks, column permutations inside column blocks.
// Blocks: indices [0,2) and [2,r) on both sides.
// Canonical = lexicographically largest row-major string (as proven in LOG: it is doubly lexical).

pub fn block_of(i: usize) -> usize {
    if i < 2 { 0 } else { 1 }
}

/// Returns lex-max row-major matrix over permutations within blocks, and the number of
/// (row perm, col perm) pairs achieving it (= automorphism group order).
pub fn canon(mat: &Vec<Vec<i64>>) -> (Vec<i64>, u64) {
    let r = mat.len();
    let mut best: Option<Vec<i64>> = None;
    let mut count: u64 = 0;
    // ordered partition of columns: list of cells (each a Vec of column indices), cells in order
    let cells: Vec<Vec<usize>> = vec![(0..2).collect(), (2..r).collect()];
    let used = vec![false; r];
    let mut prefix: Vec<i64> = Vec::new();
    rec(mat, 0, &used, &cells, &mut prefix, &mut best, &mut count);
    (best.unwrap(), count)
}

fn row_string(mat: &Vec<Vec<i64>>, row: usize, cells: &Vec<Vec<usize>>) -> Vec<i64> {
    let mut s = Vec::new();
    for c in cells {
        let mut v: Vec<i64> = c.iter().map(|&j| mat[row][j]).collect();
        v.sort_unstable_by(|a, b| b.cmp(a));
        s.extend(v);
    }
    s
}

fn refine(mat: &Vec<Vec<i64>>, row: usize, cells: &Vec<Vec<usize>>) -> (Vec<Vec<usize>>, u64) {
    // split each cell by value in `row`, descending. returns new cells and the multiplicity factor
    // contributed by cells that become final singletons? (not needed) -> factor 1
    let mut out = Vec::new();
    for c in cells {
        let mut vals: Vec<i64> = c.iter().map(|&j| mat[row][j]).collect();
        vals.sort_unstable_by(|a, b| b.cmp(a));
        vals.dedup();
        for v in vals {
            let sub: Vec<usize> = c.iter().cloned().filter(|&j| mat[row][j] == v).collect();
            out.push(sub);
        }
    }
    (out, 1)
}

fn rec(
    mat: &Vec<Vec<i64>>,
    pos: usize,
    used: &Vec<bool>,
    cells: &Vec<Vec<usize>>,
    prefix: &mut Vec<i64>,
    best: &mut Option<Vec<i64>>,
    count: &mut u64,
) {
    let r = mat.len();
    // early compare: if prefix already smaller than best's prefix, prune; if larger, reset
    if let Some(b) = best.as_ref() {
        let l = prefix.len();
        match prefix[..].cmp(&b[..l]) {
            std::cmp::Ordering::Less => return,
            std::cmp::Ordering::Greater => {
                *best = None;
                *count = 0;
            }
            _ => {}
        }
    }
    if pos == r {
        // remaining column cells: each permutation within a cell preserves the matrix
        let mut f: u64 = 1;
        for c in cells {
            for k in 1..=c.len() as u64 {
                f *= k;
            }
        }
        match best.as_ref() {
            None => {
                *best = Some(prefix.clone());
                *count = f;
            }
            Some(b) => {
                if prefix[..] == b[..] {
                    *count += f;
                } else if prefix[..] > b[..] {
                    *best = Some(prefix.clone());
                    *count = f;
                }
            }
        }
        return;
    }
    let blk = block_of(pos);
    // candidate rows: unused rows in block blk
    let mut cand: Vec<(usize, Vec<i64>)> = Vec::new();
    for i in 0..r {
        if !used[i] && block_of(i) == blk {
            cand.push((i, row_string(mat, i, cells)));
        }
    }
    let mx = cand.iter().map(|c| c.1.clone()).max().unwrap();
    for (i, s) in cand {
        if s != mx {
            continue;
        }
        let (nc, _) = refine(mat, i, cells);
        let mut u2 = used.clone();
        u2[i] = true;
        let l = prefix.len();
        prefix.extend(s.iter());
        rec(mat, pos + 1, &u2, &nc, prefix, best, count);
        prefix.truncate(l);
    }
}

pub fn transpose(mat: &Vec<Vec<i64>>) -> Vec<Vec<i64>> {
    let r = mat.len();
    (0..r).map(|j| (0..r).map(|i| mat[i][j]).collect()).collect()
}
