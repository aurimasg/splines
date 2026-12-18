
#pragma once


#include "Base.h"
#include "CurveArray.h"
#include "FloatPoint.h"


extern void SolveQuarticC3Cyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept;


extern void SolveQuarticC3Acyclic(const U32 count, const FloatPoint *knots,
    CurveArray<CubicCurve> &curves, const double tolerance) noexcept;
