
#pragma once


#include "Base.h"
#include "CurveArray.h"
#include "FloatPoint.h"


template <typename T>
static inline void CreateLineSegments(const U32 count,
    const FloatPoint *const knots, const bool cyclic,
    CurveArray<T> &curves) noexcept
{
    curves.Erase();

    if (count < 2U or knots == nullptr) {
        return;
    }

    curves.Restart(knots[0]);

    for (U32 i = 1U; i < count; i++) {
        curves.LineTo(knots[i]);
    }

    if (cyclic) {
        curves.LineTo(knots[0]);
    }
}
