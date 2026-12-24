//--- Copyright (C) 2025 Saki Komikado <komietty@gmail.com>,
//--- This Source Code Form is subject to the terms of the Mozilla Public License v.2.0.

#![allow(clippy::too_many_arguments)]
#![allow(clippy::cast_abs_to_unsigned)]
#![allow(unused_braces)]

mod manifold;
mod triangulation;
mod simplification;
mod common;
mod values;
mod boolean03;
mod boolean45;
mod tests;

use crate::boolean03::boolean03;
use crate::boolean45::boolean45;
use crate::simplification::simplify_topology;
use crate::triangulation::triangulate;
use crate::common::*;
use crate::values::*;
use crate::manifold::*;

pub use crate::common::{Real, Vec2, Vec3, Vec4, Mat3, K_PRECISION};

pub mod prelude {
    pub use crate::common::OpType;
    pub use crate::manifold::Manifold;
    pub use crate::{compute_boolean, compute_boolean_with_sources, BooleanError, FaceSource};
}

pub trait Data: Clone + Send + Sync + std::fmt::Debug + PartialEq + Default + std::ops::Add<Output = Self> + std::ops::Mul<Real, Output = Self> {}
impl<T> Data for T where T: Clone + Send + Sync + std::fmt::Debug + PartialEq + Default + std::ops::Add<Output = T> + std::ops::Mul<Real, Output = T> {}


/// Why a Boolean gives no manifold.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BooleanError {
    /// The result has no faces, which a manifold cannot hold.
    Empty,
    /// The result could not be built.
    Failed(String),
}

impl From<String> for BooleanError {
    fn from(e: String) -> Self {
        BooleanError::Failed(e)
    }
}

impl std::fmt::Display for BooleanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BooleanError::Empty => write!(f, "the result is empty"),
            BooleanError::Failed(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for BooleanError {}

/// A source triangle reference retained by a Boolean operation.
/// See [`compute_boolean_with_sources`] for coplanar simplification semantics.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FaceSource {
    /// 0 for the first operand, 1 for the second.
    pub operand: usize,
    /// Triangle index in the operand's original constructor input.
    pub triangle: usize,
}

/// Compute a Boolean operation, returning `BooleanError::Empty` when no faces remain.
pub fn compute_boolean<S: Data>(
    mp: &Manifold<S>,
    mq: &Manifold<S>,
    op: OpType,
) -> Result<Manifold<S>, BooleanError> {
    compute_boolean_with_sources(mp, mq, op).map(|(m, _)| m)
}

/// Compute a Boolean and return one source reference per result face, in face order.
///
/// The operand is 0 for `mp` and 1 for `mq`. Triangle indices refer to the original
/// constructor input, before degenerate triangles are removed and faces sorted.
/// Simplification may merge coplanar triangles: the reference identifies a source
/// plane, not necessarily a triangle containing the entire result face. `None`
/// means no input reference was retained. Sources refer to the immediate operands,
/// not recursively to operands of earlier Boolean operations.
pub fn compute_boolean_with_sources<S: Data>(
    mp: &Manifold<S>,
    mq: &Manifold<S>,
    op: OpType,
) -> Result<(Manifold<S>, Vec<Option<FaceSource>>), BooleanError> {

    let eps = mp.eps.max(mq.eps);
    let tol = mp.tol.max(mq.tol);

    let     b03 = boolean03(mp, mq, &op);
    let mut b45 = boolean45(mp, mq, &b03, &op);
    let mut trg = triangulate(mp, mq, &b45, eps)?;
    let mut val = annotate(&mut trg.hs, &b45.ps, &trg.rs, mp, mq, eps);

    simplify_topology(
        &mut trg.hs,
        &mut b45.ps,
        &mut trg.ns,
        &mut trg.rs,
        &mut val,
        b45.nv_from_p,
        b45.nv_from_q,
        eps
    );

    let refs = trg.hs.chunks(3).zip(&trg.rs)
        .filter(|(hs, _)| hs[0].pair().is_some())
        .map(|(_, r)| *r).collect::<Vec<_>>();

    cleanup_unused_verts(
        &mut b45.ps,
        &mut trg.hs
    );

    if trg.hs.is_empty() { return Err(BooleanError::Empty); }

    let result = Manifold::new_impl(
        b45.ps,
        trg.hs,
        val,
        Some(eps),
        Some(tol)
    )?;
    let sources = result.original_idx.iter().map(|&f| {
        let r = refs.get(f)?;
        let operand = match r.mid {
            0 => mp,
            1 => mq,
            _ => return None,
        };
        let triangle = *operand.original_idx.get(r.fid)?;
        Some(FaceSource { operand: r.mid, triangle })
    }).collect();
    Ok((result, sources))
}





