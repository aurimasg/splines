
#pragma once


#include "Base.h"
#include "FloatPoint.h"


/**
 * Describes a spline which is a sum of equal B-splines, one centered at each
 * knot. Parameter interval between neighbouring knots is one. B-spline
 * reaches two knots to each side of its center so spline passes through a
 * knot when
 *
 *     c[i - 2] + Near c[i - 1] + Center c[i] + Near c[i + 1] + c[i + 2] =
 *         Scale knot[i]
 *
 * where c are the coefficients of B-spline.
 */
struct BSplineInterpolationRule final {

    /**
     * Value of a B-spline at its center, times Scale.
     */
    double Center = 0.0;


    /**
     * Value of a B-spline at a knot next to its center, times Scale.
     */
    double Near = 0.0;


    /**
     * One over the value of a B-spline at the second knot from its center.
     */
    double Scale = 0.0;


    /**
     * End rule of open spline. Coefficient of B-spline centered one interval
     * before the first knot is
     *
     *     FirstOutside[0] c[0] + FirstOutside[1] c[1] + FirstOutside[2] c[2]
     *
     * The same rule mirrored gives the coefficient one interval after the
     * last knot.
     */
    double FirstOutside[3] = {
        0.0,
        0.0,
        0.0
    };


    /**
     * The same for the B-spline centered two intervals before the first
     * knot.
     */
    double SecondOutside[3] = {
        0.0,
        0.0,
        0.0
    };
};


/**
 * Solves coefficients of spline that passes through the input knots.
 *
 * @param rule B-spline values and end rule of the spline. Near must be
 * greater than 4, and Center must be greater than 2 Near - 2 and at most
 * Near squared / 4 + 2.
 *
 * @param count Input knot count. Must be at least three.
 *
 * @param knots Array of count finite knot positions. It must not be nullptr.
 *
 * @param isCyclic True for a closed spline, false for an open one.
 *
 * @param coefficients A count + 5 coefficients. Coefficient at index i
 * belongs to the B-spline centered at knot i - 2. A closed spline continues
 * around, and open spline continues with its end rule, which leaves the last
 * value unused. It must not be nullptr.
 */
extern void SolveBSplineInterpolation(const BSplineInterpolationRule &rule,
    const U32 count, const FloatPoint *const knots, const bool isCyclic,
    FloatPoint *const coefficients) noexcept;
