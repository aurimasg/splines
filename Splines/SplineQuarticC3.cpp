
#include "BSplineInterpolation.h"
#include "LineSegments.h"
#include "PolynomialSpan.h"
#include "SplineQuarticC3.h"


/*
 * The spline is a sum of quartic B-splines, one centered at each knot. Such
 * B-splines have their joins halfway between the knots. Values of a quartic
 * B-spline at its center and at the two knots to each side are 230, 76 and
 * 1, over 384.
 *
 * An open spline has the second and the third derivatives of zero at its
 * ends. In B-spline coefficients c these are
 *
 *     c[2] + 4 c[1] - 10 c[0] + 4 c[-1] + c[-2] = 0
 *     c[2] - 2 c[1] + 2 c[-1] - c[-2] = 0
 *
 * which give the two coefficients outside of the knots.
 */
static constexpr const BSplineInterpolationRule QuarticRule = {
    230.0,
    76.0,
    384.0,
    {
        5.0 / 3.0,
        -1.0 / 3.0,
        -1.0 / 3.0
    },
    {
        10.0 / 3.0,
        -8.0 / 3.0,
        1.0 / 3.0
    }
};


/**
 * Calculates one half of the quartic curve that has a knot in its middle.
 *
 * @param coefficients Five coefficients, of B-splines centered from two
 * knots before the knot through two knots after it.
 *
 * @param isSecond False for the half that ends at the knot, true for the
 * half that starts at it.
 *
 * @param half Receives five Bézier points of the half.
 */
static void QuarticCalculateHalf(const FloatPoint *const coefficients,
    const bool isSecond, FloatPoint *const half) noexcept
{
    static constexpr const double scale = 1.0 / 24.0;

    const FloatPoint *const c = coefficients;

    // Bézier points of the whole quartic curve.
    const FloatPoint points[5] = {
        (c[0] + c[1] * 11.0 + c[2] * 11.0 + c[3]) * scale,
        (c[1] * 8.0 + c[2] * 14.0 + c[3] * 2.0) * scale,
        (c[1] * 4.0 + c[2] * 16.0 + c[3] * 4.0) * scale,
        (c[1] * 2.0 + c[2] * 14.0 + c[3] * 8.0) * scale,
        (c[1] + c[2] * 11.0 + c[3] * 11.0 + c[4]) * scale
    };

    // De Casteljau subdivision in the middle. Each level keeps its first
    // point for the first half and its last point for the second one.
    FloatPoint level[5] = {
        points[0],
        points[1],
        points[2],
        points[3],
        points[4]
    };

    for (U32 remaining = 4U; ; remaining--) {
        const U32 position = 4U - remaining;

        if (isSecond) {
            half[remaining] = level[remaining];
        } else {
            half[position] = level[0];
        }

        if (remaining == 0U) {
            break;
        }

        for (U32 index = 0U; index < remaining; index++) {
            level[index] = (level[index] + level[index + 1U]) * 0.5;
        }
    }
}


/**
 * Appends cubic curves for the spline between two knots. It is the second
 * half of the quartic curve around the start knot and the first half of the
 * quartic curve around the end knot.
 *
 * @param coefficients Six coefficients, of B-splines centered from two knots
 * before the start knot through two knots after the end knot.
 */
static void QuarticAppendSpan(const FloatPoint start, const FloatPoint end,
    const FloatPoint *const coefficients, const double tolerance,
    CurveArray<CubicCurve> &curves) noexcept
{
    FloatPoint startHalf[5];
    FloatPoint endHalf[5];

    QuarticCalculateHalf(coefficients, true, startHalf);
    QuarticCalculateHalf(coefficients + 1U, false, endHalf);

    PolynomialSpan span(start, end, 2U);

    span.SetPiece(0U, 4U, startHalf);
    span.SetPiece(1U, 4U, endHalf);
    span.AppendCubics(tolerance, curves);
}


static void QuarticSolve(const U32 count, const FloatPoint *const knots,
    const bool cyclic, CurveArray<CubicCurve> &curves,
    const double tolerance) noexcept
{
    ASSERT(count >= 3U);
    ASSERT(knots != nullptr);
    ASSERT(tolerance > 0.0);

    FloatPoint *const coefficients = AllocElements<FloatPoint>(count + 5U);

    SolveBSplineInterpolation(QuarticRule, count, knots, cyclic,
        coefficients);

    const U32 spanCount = cyclic ? count : count - 1U;

    curves.Restart(knots[0]);

    for (U32 index = 0U; index < spanCount; index++) {
        const U32 next = (index + 1U) % count;

        QuarticAppendSpan(knots[index], knots[next], coefficients + index,
            tolerance, curves);
    }

    Dealloc(coefficients);
}


void SolveQuarticC3Cyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept
{
    if (count < 3U) {
        CreateLineSegments(count, knots, true, curves);
    } else {
        QuarticSolve(count, knots, true, curves, tolerance);
    }
}


void SolveQuarticC3Acyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept
{
    if (count < 3U) {
        CreateLineSegments(count, knots, false, curves);

        return;
    }

    QuarticSolve(count, knots, false, curves, tolerance);
}
