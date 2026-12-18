
#pragma once


#include "Base.h"
#include "CurveArray.h"
#include "FloatPoint.h"


extern void SolveQuinticC4Cyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept;


extern void SolveQuinticC4Acyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept;
