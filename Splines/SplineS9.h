
#pragma once


#include "CurveArray.h"
#include "FloatPoint.h"


/**
 * Control points of the two ends of an open S9 spline.
 */
struct S9SplineEndControls final {
    FloatPoint StartControl;
    FloatPoint EndControl;
    bool HasStartControl = false;
    bool HasEndControl = false;
};


static constexpr double const S9MinCubicApproximationError = 1e-8;
static constexpr double const S9MaxCubicApproximationError = 1e-2;
static constexpr double const S9CubicApproximationError = 1e-5;


STATIC_ASSERT(S9MinCubicApproximationError > 0.0);
STATIC_ASSERT(S9MinCubicApproximationError <= S9CubicApproximationError);
STATIC_ASSERT(S9CubicApproximationError <= S9MaxCubicApproximationError);


extern void S9SolveAcyclicExplicit(const U32 count,
    const FloatPoint *const knots, const S9SplineEndControls &controls,
    const double maximumError, CurveArray<CubicCurve> &curves) noexcept;


extern void S9SolveAcyclic(const U32 count, const FloatPoint *const knots,
    const double maximumError, CurveArray<CubicCurve> &curves) noexcept;


extern void S9SolveCyclic(const U32 count, const FloatPoint *const knots,
    const double maximumError, CurveArray<CubicCurve> &curves) noexcept;
