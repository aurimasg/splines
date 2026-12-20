
#include "BSplineInterpolation.h"
#include "LineSegments.h"
#include "PolynomialSpan.h"
#include "SplineQuinticC4.h"


/*
 * The spline is a sum of quintic B-splines, one centered at each knot. Values
 * of a quintic B-spline at its center and at the two knots to each side are
 * 66, 26 and 1, over 120.
 *
 * An open spline has the third and the fourth derivatives of zero at its
 * ends. In B-spline coefficients c these are
 *
 *     c[2] - 2 c[1] + 2 c[-1] - c[-2] = 0
 *     c[2] - 4 c[1] + 6 c[0] - 4 c[-1] + c[-2] = 0
 *
 * which give the two coefficients outside of the knots.
 */
static constexpr const BSplineInterpolationRule QuinticRule = {
    66.0,
    26.0,
    120.0,
    {
        3.0,
        -3.0,
        1.0
    },
    {
        6.0,
        -8.0,
        3.0
    }
};


/**
 * Appends cubic curves for the quintic curve between two knots.
 *
 * @param coefficients Six coefficients, of B-splines centered from two knots
 * before the start knot through two knots after the end knot.
 */
static void QuinticAppendSpan(const FloatPoint start, const FloatPoint end,
    const FloatPoint *const coefficients, const double tolerance,
    CurveArray<CubicCurve> &curves) noexcept
{
    static constexpr const double scale = 1.0 / 120.0;

    const FloatPoint *const c = coefficients;

    // Bézier points of the quintic curve.
    const FloatPoint points[6] = {
        (c[0] + c[1] * 26.0 + c[2] * 66.0 + c[3] * 26.0 + c[4]) * scale,
        (c[1] * 16.0 + c[2] * 66.0 + c[3] * 36.0 + c[4] * 2.0) * scale,
        (c[1] * 8.0 + c[2] * 60.0 + c[3] * 48.0 + c[4] * 4.0) * scale,
        (c[1] * 4.0 + c[2] * 48.0 + c[3] * 60.0 + c[4] * 8.0) * scale,
        (c[1] * 2.0 + c[2] * 36.0 + c[3] * 66.0 + c[4] * 16.0) * scale,
        (c[1] + c[2] * 26.0 + c[3] * 66.0 + c[4] * 26.0 + c[5]) * scale
    };

    PolynomialSpan span(start, end, 1U);

    span.SetPiece(0U, 5U, points);
    span.AppendCubics(tolerance, curves);
}


static void QuinticSolve(const U32 count, const FloatPoint *const knots,
    const bool cyclic, CurveArray<CubicCurve> &curves,
    const double tolerance) noexcept
{
    ASSERT(count >= 3U);
    ASSERT(knots != nullptr);
    ASSERT(tolerance > 0.0);

    FloatPoint *const coefficients = AllocElements<FloatPoint>(count + 5U);

    SolveBSplineInterpolation(QuinticRule, count, knots, cyclic,
        coefficients);

    const U32 spanCount = cyclic ? count : count - 1U;

    curves.Restart(knots[0]);

    for (U32 index = 0U; index < spanCount; index++) {
        const U32 next = (index + 1U) % count;

        QuinticAppendSpan(knots[index], knots[next], coefficients + index,
            tolerance, curves);
    }

    Dealloc(coefficients);
}


void SolveQuinticC4Cyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept
{
    if (count < 3U) {
        CreateLineSegments(count, knots, true, curves);

        return;
    }

    QuinticSolve(count, knots, true, curves, tolerance);
}


void SolveQuinticC4Acyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept
{
    if (count < 3U) {
        CreateLineSegments(count, knots, false, curves);
    } else {
        QuinticSolve(count, knots, false, curves, tolerance);
    }
}
