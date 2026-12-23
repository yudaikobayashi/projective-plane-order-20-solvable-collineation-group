// PG(2,8) control: H = <sigma> x <u>, sigma = Frobenius, u = J3 (unipotent Jordan block over F2).
// Builds the K-orbit data E_ij in Z[K] (K = H/<t>, t = u^2) in the same normalization as engine.rs.
use std::collections::HashMap;

fn gmul(a: u8, b: u8) -> u8 {
    // GF(8), x^3 = x + 1
    let mut r: u16 = 0;
    for i in 0..3 {
        if (b >> i) & 1 == 1 {
            r ^= (a as u16) << i;
        }
    }
    for i in (3..5).rev() {
        if (r >> i) & 1 == 1 {
            r ^= 0b1011 << (i - 3);
        }
    }
    r as u8
}
fn ginv(a: u8) -> u8 {
    (1..8u8).find(|&b| gmul(a, b) == 1).unwrap()
}
fn norm(v: [u8; 3]) -> [u8; 3] {
    let k = (0..3).find(|&i| v[i] != 0).unwrap();
    let c = ginv(v[k]);
    [gmul(v[0], c), gmul(v[1], c), gmul(v[2], c)]
}

pub struct Pg8 {
    pub pts: Vec<[u8; 3]>,
    pub lines: Vec<Vec<usize>>, // point sets (sorted)
    pub ldual: Vec<[u8; 3]>,
}

pub fn build() -> Pg8 {
    let mut pts = Vec::new();
    for a in 0..8u8 {
        for b in 0..8u8 {
            for c in 0..8u8 {
                let v = [a, b, c];
                if v != [0, 0, 0] && norm(v) == v {
                    pts.push(v);
                }
            }
        }
    }
    let mut lines = Vec::new();
    let mut ldual = Vec::new();
    for d in pts.clone() {
        let s: Vec<usize> = (0..pts.len())
            .filter(|&i| {
                let p = pts[i];
                (gmul(p[0], d[0]) ^ gmul(p[1], d[1]) ^ gmul(p[2], d[2])) == 0
            })
            .collect();
        lines.push(s);
        ldual.push(d);
    }
    Pg8 { pts, lines, ldual }
}

/// Returns (E in Z[K] as Vec<Vec<Vec<i32>>> with K encoded s*3 + x, R = 6) and a description.
pub fn kdata() -> (Vec<Vec<Vec<i32>>>, String) {
    let pg = build();
    let np = pg.pts.len();
    let pidx: HashMap<[u8; 3], usize> = pg.pts.iter().enumerate().map(|(i, &p)| (p, i)).collect();
    let mut lidx: HashMap<Vec<usize>, usize> = HashMap::new();
    for (i, l) in pg.lines.iter().enumerate() {
        lidx.insert(l.clone(), i);
    }
    let frob = |p: [u8; 3]| norm([gmul(p[0], p[0]), gmul(p[1], p[1]), gmul(p[2], p[2])]);
    let jact = |p: [u8; 3]| norm([p[0] ^ p[1], p[1] ^ p[2], p[2]]);
    let perm_of = |f: &dyn Fn([u8; 3]) -> [u8; 3]| -> Vec<usize> { (0..np).map(|i| pidx[&f(pg.pts[i])]).collect() };
    let sig = perm_of(&frob);
    let uu = perm_of(&jact);
    let comp = |a: &Vec<usize>, b: &Vec<usize>| -> Vec<usize> { (0..np).map(|i| a[b[i]]).collect() }; // a after b
    let id: Vec<usize> = (0..np).collect();
    let mut sp = vec![id.clone()];
    for k in 1..3 {
        sp.push(comp(&sig, &sp[k - 1]));
    }
    let mut up = vec![id.clone()];
    for k in 1..4 {
        up.push(comp(&uu, &up[k - 1]));
    }
    assert_eq!(comp(&sig, &sp[2]), id);
    assert_eq!(comp(&uu, &up[3]), id);
    let t = up[2].clone();
    // K element g = (x,s) -> sigma^x u^s
    let kel: Vec<Vec<usize>> = (0..6).map(|g| comp(&sp[g % 3], &up[g / 3])).collect();
    let lmap = |p: &Vec<usize>, l: usize| -> usize {
        let mut s: Vec<usize> = pg.lines[l].iter().map(|&x| p[x]).collect();
        s.sort();
        lidx[&s]
    };
    let ell = lidx[&pg.lines[pidx[&[0, 0, 1]]]]; // dual (0,0,1): z = 0
    let cpt = pidx[&[1, 0, 0]];
    assert!(pg.lines[ell].contains(&cpt));
    // check t fixes exactly ell's points
    for i in 0..np {
        assert_eq!(t[i] == i, pg.lines[ell].contains(&i));
    }
    let is_f = |i: usize| pg.pts[i].iter().all(|&c| c <= 1);
    let is_fl = |l: usize| pg.ldual[l].iter().all(|&c| c <= 1);
    let on = |p: usize, l: usize| pg.lines[l].contains(&p);
    let clines: Vec<usize> = (0..np).filter(|&l| on(cpt, l) && l != ell).collect();
    let fcl: Vec<usize> = clines.iter().cloned().filter(|&l| is_fl(l)).collect();
    assert_eq!(fcl.len(), 2);
    let m1 = fcl[0];
    let fell: Vec<usize> = pg.lines[ell].iter().cloned().filter(|&p| is_f(p) && p != cpt).collect();
    assert_eq!(fell.len(), 2);
    let p1 = fell[0];
    // STD point = t-orbit of affine point, STD line = t-orbit of line not through C
    let porb = |p: usize| -> (usize, usize) { let a = p.min(t[p]); (a, p.max(t[p])) };
    let tl = |l: usize| lmap(&t, l);
    let lorb = |l: usize| -> (usize, usize) { let b = tl(l); (l.min(b), l.max(b)) };
    let inc = |x: (usize, usize), l: (usize, usize)| on(x.0, l.0) || on(x.0, l.1) || on(x.1, l.0) || on(x.1, l.1);
    let gp = |g: usize, x: (usize, usize)| porb(kel[g][x.0]);
    let gl = |g: usize, l: (usize, usize)| lorb(lmap(&kel[g], l.0));
    let x0 = porb(pg.lines[m1].iter().cloned().find(|&p| is_f(p) && p != cpt).unwrap());
    let l0 = lorb((0..np).find(|&l| is_fl(l) && on(p1, l) && l != ell).unwrap());
    let x1 = porb(pg.lines[m1].iter().cloned().find(|&p| !is_f(p) && p != cpt).unwrap());
    let l1 = lorb((0..np).find(|&l| !is_fl(l) && on(p1, l) && l != ell).unwrap());
    let m0 = clines.iter().cloned().find(|&l| !is_fl(l)).unwrap();
    let ubar = 3usize;
    let mut xs: Vec<(usize, usize)> = Vec::new();
    for &p in &pg.lines[m0] {
        if p != cpt && !xs.contains(&porb(p)) {
            xs.push(porb(p));
        }
    }
    assert_eq!(xs.len(), 4);
    let ul0 = gl(ubar, l0);
    xs.sort_by_key(|&x| if inc(x, l0) { 0 } else if inc(x, ul0) { 1 } else { 2 });
    assert!(inc(xs[0], l0) && inc(xs[1], ul0) && !inc(xs[2], l0) && !inc(xs[2], ul0));
    let r0 = pg.lines[ell].iter().cloned().find(|&p| p != cpt && !is_f(p)).unwrap();
    let mut ls: Vec<(usize, usize)> = Vec::new();
    for l in 0..np {
        if on(r0, l) && l != ell && !ls.contains(&lorb(l)) {
            ls.push(lorb(l));
        }
    }
    assert_eq!(ls.len(), 4);
    let ux0 = gp(ubar, x0);
    ls.sort_by_key(|&l| if inc(x0, l) { 0 } else if inc(ux0, l) { 1 } else { 2 });
    let mut px = vec![x0, x1];
    px.extend(xs);
    let mut pl = vec![l0, l1];
    pl.extend(ls);
    let r = 6;
    let mut e = vec![vec![vec![0i32; 6]; r]; r];
    for i in 0..r {
        for j in 0..r {
            for g in 0..6 {
                if inc(gp(g, px[i]), pl[j]) {
                    e[i][j][g] = 1;
                }
            }
        }
    }
    let desc = format!("C={:?} ell={:?} m1={:?} P1={:?} R0={:?}", pg.pts[cpt], pg.ldual[ell], pg.ldual[m1], pg.pts[p1], pg.pts[r0]);
    (e, desc)
}
