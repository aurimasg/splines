
#pragma once


#include "Base.h"
#include "CurveArray.h"
#include "FloatPoint.h"


/**
 * Implements Hobby spline.
 *
 * @param count A number of knots in knot array. At least three are
 * required. Two produce line segments from the first knot to the second one
 * and back. Fewer produce an empty result.
 *
 * @param knots Pointer to knots. If `count` is greater than 0, this pointer
 * must not be nullptr.
 */
extern void SolveHobbyCyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves);


extern void SolveHobbyAcyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double omega);
