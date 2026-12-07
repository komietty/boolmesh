//--- Copyright (C) 2025 Saki Komikado <komietty@gmail.com>,
//--- This Source Code Form is subject to the terms of the Mozilla Public License v.2.0.

pub mod dedup;
pub mod re_swap;
pub mod collapse;
use crate::{Data, Real, Half, Tref, next_of, Vec2, Vec3};
use collapse::{collapse_edge, collapse_short_edges, collapse_collinear_edges};
use dedup::dedupe_edges;
use re_swap::swap_degenerates;

pub fn simplify_topology<S: Data>(
    hs: &mut Vec<Half>,
    ps: &mut Vec<Vec3>,
    ns: &mut Vec<Vec3>,
    rs: &mut Vec<Tref>,
    vs: &mut Vec<S>,
    nv_from_p: usize,
    nv_from_q: usize,
    eps: Real,
) {
    // Triangulation can remove only part of a triangle. Complete these deletions
    // before the vertex walks, which require fully paired or fully removed faces.
    repair_mixed_triangles(hs);
    let nv = nv_from_p + nv_from_q;
    split_pinched_vert(hs, ps);
    dedupe_edges(ps, hs, ns, rs);
    collapse_short_edges(hs, ps, ns,     rs, nv, !vs.is_empty(), eps);
    collapse_collinear_edges(hs, ps, ns, rs, nv, !vs.is_empty(), eps);
    swap_degenerates(hs, ps, ns, rs, vs, nv, eps);
}

/// For each triangle containing a mix of defaulted and valid halfedges,
/// complete the deletion: re-pair the neighbors of the valid halfedges to
/// bridge the gap, then default all 3 halfedges. Iterates until converged
/// (since re-pairing can expose new mixed triangles).
///
/// A halfedge is considered "defaulted" if `pair == usize::MAX`. This catches
/// both fully-defaulted halfedges (from `tri_halfs` overlap removal) and
/// halfedges whose twin was independently removed.
fn repair_mixed_triangles(hs: &mut [Half]) {
    let nt = hs.len() / 3;
    loop {
        let mut changed = false;
        for t in 0..nt {
            let i0 = t * 3;
            let d0 = hs[i0].pair == usize::MAX;
            let d1 = hs[i0 + 1].pair == usize::MAX;
            let d2 = hs[i0 + 2].pair == usize::MAX;
            let defaulted = d0 as u32 + d1 as u32 + d2 as u32;
            if defaulted == 0 || defaulted == 3 { continue; }

            // Collect indices of the non-defaulted halfedges' pairs (twins
            // in other triangles) so we can bridge them.
            let mut valid_twins: [usize; 3] = [usize::MAX; 3];
            let mut n = 0;
            for k in 0..3 {
                let p = hs[i0 + k].pair;
                if p != usize::MAX && p < hs.len() {
                    valid_twins[n] = p;
                    n += 1;
                }
            }

            // Bridge neighbors: re-pair them to each other. When n == 2 we
            // connect them cleanly. When n == 1 the single twin becomes a
            // boundary halfedge — its pair propagates as MAX and this
            // triangle's neighbor will be picked up on the next iteration.
            if n == 2 {
                hs[valid_twins[0]].pair = valid_twins[1];
                hs[valid_twins[1]].pair = valid_twins[0];
            } else if n == 1 {
                hs[valid_twins[0]].pair = usize::MAX;
            }

            for k in 0..3 {
                hs[i0 + k] = Half { prop: hs[i0 + k].prop, ..Half::default() };
            }
            changed = true;
        }
        if !changed { break; }
    }
}

fn head_of(hs: &[Half], i: usize) -> usize { hs[i].head }
fn tail_of(hs: &[Half], i: usize) -> usize { hs[i].tail }
fn pair_of(hs: &[Half], i: usize) -> usize { hs[i].pair }
fn pair_up(hs: &mut[Half], i: usize, j: usize) { hs[i].pair = j; hs[j].pair = i; }
fn hids_of(i: usize) -> (usize, usize, usize) { let j = next_of(i); let k = next_of(j); (i, j, k) }

// When bgn halfedge and end halfedge are heading to the same vertex,
// and if collapsing the tail vertex as well, this function creates two loops.
// Beware the needless loop is not necessarily eliminated from the mesh because
// halfedges of the tail side might be connected to other triangles (would be folded though).
fn form_loops(
    hs: &mut [Half],
    ps: &mut Vec<Vec3>,
    bgn: usize,
    end: usize
) {
    ps.push(ps[tail_of(hs, bgn)]);
    ps.push(ps[head_of(hs, bgn)]);
    let bgn_vid = ps.len() - 2;
    let end_vid = ps.len() - 1;

    let bgn_pair = pair_of(hs, bgn);
    let end_pair = pair_of(hs, end);

    update_vid_around_star(hs, bgn_pair, end_pair, bgn_vid);
    update_vid_around_star(hs, end, bgn, end_vid);

    hs[bgn].pair = end_pair;
    hs[end_pair].pair = bgn;
    hs[end].pair = bgn_pair;
    hs[bgn_pair].pair = end;

    remove_if_folded(hs, ps, end);
}

// Removing fold paired triangles from the mesh. The process is either of:
// 1. Non-2-manifold, two triangles are completely isolated from the mesh
// 2. Non-2-manifold, one vertex is isolated from the mesh
// 3. Topologically valid, but just two vertex positions are the same
// Beware the case that triangles only connected at a vertex but not by halfedge
// are eliminated by split_pinched_vert and dedupe_edges functions.
fn remove_if_folded(
    hs: &mut [Half],
    ps: &mut [Vec3],
    hid: usize
) {
    let (i0, i1, i2) = hids_of(hid);
    let (j0, j1, j2) = hids_of(pair_of(hs, hid));

    if hs[i1].pair().is_none() || head_of(hs, i1) != head_of(hs, j1) { return; }

    match (pair_of(hs, i1) == j2, pair_of(hs, i2) == j1) {
        (true, true)  => for i in [i0, i1, i2] { ps[tail_of(hs, i)] = Vec3::NAN; },
        (true, false) => { ps[tail_of(hs, i1)] = Vec3::NAN; }
        (false, true) => { ps[tail_of(hs, j1)] = Vec3::NAN; }
        _ => {} // topo valid
    }
    pair_up(hs, hs[i1].pair, hs[j2].pair);
    pair_up(hs, hs[i2].pair, hs[j1].pair);
    for i in [i0, i1, i2] { hs[i] = Half::default(); }
    for j in [j0, j1, j2] { hs[j] = Half::default(); }
}

fn split_pinched_vert(
    hs: &mut [Half],
    ps: &mut Vec<Vec3>
) {
    let mut v_processed = vec![false; ps.len()];
    let mut h_processed = vec![false; hs.len()];

    for hid in 0..hs.len() {
        if h_processed[hid] { continue; }
        let mut vid = hs[hid].tail;
        if vid == usize::MAX { continue; }
        if v_processed[vid] {
            ps.push(ps[vid]);
            vid = ps.len() - 1;
        } else { v_processed[vid] = true; }

        // loop halfedges around their tail ccw way
        let mut cur = hid;
        loop {
            cur = next_of(hs[cur].pair);
            h_processed[cur] = true;
            hs[cur].tail = vid;
            hs[hs[cur].pair].head = vid;
            if cur == hid { break; }
        }
    }
}

fn update_vid_around_star(
    hs: &mut [Half],
    bgn: usize, // incoming bgn halfedge id (inclusive)
    end: usize, // incoming end halfedge id (exclusive)
    vid: usize, // alternative vid
) {
    let mut cur = bgn;
    while cur != end {
        hs[cur].head = vid; cur = next_of(cur);
        hs[cur].tail = vid; cur = pair_of(hs, cur);
        assert_ne!(cur, bgn);
    }
}

fn collapse_triangle(hs: &mut [Half], hids: &(usize, usize, usize)) {
    if hs[hids.1].pair().is_none() { return; }
    let pair1 = pair_of(hs, hids.1);
    let pair2 = pair_of(hs, hids.2);
    hs[pair1].pair = pair2;
    hs[pair2].pair = pair1;
    for i in [hids.0, hids.1, hids.2] { hs[i] = Half { prop: hs[i].prop, ..Half::default() }; }
}

fn is01_longest_2d(
    p0: &Vec2,
    p1: &Vec2,
    p2: &Vec2
) -> bool {
    let e01 = (*p1 - *p0).length_squared();
    let e12 = (*p2 - *p1).length_squared();
    let e20 = (*p0 - *p2).length_squared();
    e01 > e12 && e01 > e20
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_triangle_bridges_surviving_twins() {
        let mut hs = vec![Half::default(); 9];
        for (a, b) in [(1, 3), (2, 6), (4, 8), (5, 7)] {
            hs[a] = Half::new(0, 1, b, a);
            hs[b] = Half::new(1, 0, a, b);
        }
        repair_mixed_triangles(&mut hs);
        assert!(hs[..3].iter().all(|h| h.pair().is_none()));
        assert_eq!(hs[1].prop, 1);
        assert_eq!(hs[3].pair, 6);
        assert_eq!(hs[6].pair, 3);
        assert!(hs[3..].iter().enumerate().all(|(i, h)| hs[h.pair].pair == i + 3));
    }

    #[test]
    fn mixed_triangle_deletion_propagates_to_earlier_triangles() {
        let mut hs = vec![Half::default(); 6];
        for (a, b) in [(0, 3), (1, 2)] {
            hs[a] = Half::new(0, 1, b, a);
            hs[b] = Half::new(1, 0, a, b);
        }
        repair_mixed_triangles(&mut hs);
        assert!(hs.iter().all(|h| h.pair().is_none()));
    }
}
