
#pragma once


#include "Base.h"
#include "CurveArray.h"
#include "FloatPoint.h"


/**
 * Keeps the curve of polynomial spline between two neighbouring knots and
 * approximates it with cubic curves.
 *
 * Curve is one or two polynomial pieces of degree 5 or less. Pieces take
 * equal shares of parameter interval and must join with continuous position
 * and first derivative.
 */
struct PolynomialSpan final {

    static constexpr const U32 GreatestPieceCount = 2U;
    static constexpr const U32 GreatestDegree = 5U;


    PolynomialSpan(const FloatPoint start, const FloatPoint end,
        const U32 pieceCount) noexcept;


    void SetPiece(const U32 index, const U32 degree,
        const FloatPoint *const points) noexcept;


    void AppendCubics(const double tolerance,
        CurveArray<CubicCurve> &curves) const noexcept;

public:

    /**
     * Knot span starts at.
     */
    FloatPoint Start;


    /**
     * Knot span ends at.
     */
    FloatPoint End;


    /**
     * Number of polynomial pieces.
     */
    U32 PieceCount = 1U;


    /**
     * Coefficients of each piece in ascending powers of its own parameter,
     * which runs from 0 to 1. They are relative to start knot.
     */
    FloatPoint Coefficients[GreatestPieceCount][GreatestDegree + 1U];


    /**
     * Greatest distance of a Bézier point of any piece from the start knot.
     */
    double Size = 0.0;

private:

    PolynomialSpan() = delete;
};
