
#include "BSplineInterpolation.h"
#include "LinearSolver.h"


static void BSplineInterpolationSolveCyclic(
    const BSplineInterpolationRule &rule, const U32 count,
    double *const values) noexcept
{
    ASSERT(count >= 3U);
    ASSERT(values != nullptr);

    const double h = 0.5 * rule.Near;
    const double d = h * h - (rule.Center - 2.0);

    ASSERT(d >= 0.0);

    const double delta = Sqrt(Max(d, 0.0));

    const double diagonals[2] = {
        h + delta,
        h - delta
    };

    // Both must be greater than two for dominant diagonals.
    ASSERT(diagonals[1] > 2.0);

    double *const links = AllocElements<double>(count);
    double *const diagonal = AllocElements<double>(count);

    for (U32 index = 0U; index < count; index++) {
        links[index] = 1.0;
    }

    for (U32 pass = 0U; pass < 2U; pass++) {
        for (U32 index = 0U; index < count; index++) {
            diagonal[index] = diagonals[pass];
        }

        SolveTridiagonalCyclic(count, links, diagonal, links, values, values);
    }

    Dealloc(diagonal);
    Dealloc(links);
}


struct BSplineInterpolationBand final {
    static constexpr const U32 Reach = 2U;
    static constexpr const U32 DiagonalCount = 2U * Reach + 1U;

    double *Diagonals[DiagonalCount] = {
        nullptr,
        nullptr,
        nullptr,
        nullptr,
        nullptr
    };

    U32 Count = 0U;
};


static void BSplineInterpolationAddWeight(BSplineInterpolationBand &band,
    const U32 row, const U32 column, const double weight) noexcept
{
    ASSERT(row < band.Count);
    ASSERT(column < band.Count);
    ASSERT(column + BSplineInterpolationBand::Reach >= row);
    ASSERT(row + BSplineInterpolationBand::Reach >= column);

    const U32 diagonal = column + BSplineInterpolationBand::Reach - row;

    band.Diagonals[diagonal][row] += weight;
}


static void BSplineInterpolationAddTerm(const BSplineInterpolationRule &rule,
    BSplineInterpolationBand &band, const U32 row, const U32 position,
    const double weight) noexcept
{
    static constexpr const U32 Reach = BSplineInterpolationBand::Reach;

    const U32 count = band.Count;

    ASSERT(count >= 3U);
    ASSERT(position < count + 2U * Reach);

    if (position < Reach) {
        const double *const outside = (position + 1U == Reach) ?
            rule.FirstOutside : rule.SecondOutside;

        for (U32 i = 0U; i < 3U; i++) {
            BSplineInterpolationAddWeight(band, row, i,
                weight * outside[i]);
        }
    } else if (position >= count + Reach) {
        const double *const outside = (position == count + Reach) ?
            rule.FirstOutside : rule.SecondOutside;

        for (U32 i = 0U; i < 3U; i++) {
            BSplineInterpolationAddWeight(band, row, count - 1U - i,
                weight * outside[i]);
        }
    } else {
        BSplineInterpolationAddWeight(band, row, position - Reach, weight);
    }
}


static double BSplineInterpolationOutside(const U32 count,
    const double *const coefficients, const double *const outside,
    const bool isStart) noexcept
{
    ASSERT(count >= 3U);

    double sum = 0.0;

    for (U32 i = 0U; i < 3U; i++) {
        const U32 position = isStart ? i : count - 1U - i;

        sum += outside[i] * coefficients[position];
    }

    return sum;
}


void SolveBSplineInterpolation(const BSplineInterpolationRule &rule,
    const U32 count, const FloatPoint *const knots, const bool isCyclic,
    FloatPoint *const coefficients) noexcept
{
    ASSERT(count >= 3U);
    ASSERT(knots != nullptr);
    ASSERT(coefficients != nullptr);
    ASSERT(rule.Near > 4.0);
    ASSERT(rule.Center > 2.0 * rule.Near - 2.0);
    ASSERT(rule.Scale > 0.0);

    static constexpr const U32 reach = BSplineInterpolationBand::Reach;

    double *const x = AllocElements<double>(count);
    double *const y = AllocElements<double>(count);

    for (U32 index = 0U; index < count; index++) {
        x[index] = rule.Scale * knots[index].X;
        y[index] = rule.Scale * knots[index].Y;
    }

    if (isCyclic) {
        BSplineInterpolationSolveCyclic(rule, count, x);
        BSplineInterpolationSolveCyclic(rule, count, y);

        for (U32 i = 0U; i < count + 5U; i++) {
            const U32 s = (i + count - reach) % count;

            coefficients[i] = FloatPoint(x[s], y[s]);
        }

        Dealloc(y);
        Dealloc(x);

        return;
    }

    const double weights[BSplineInterpolationBand::DiagonalCount] = {
        1.0,
        rule.Near,
        rule.Center,
        rule.Near,
        1.0
    };

    BSplineInterpolationBand band;

    band.Count = count;

    for (U32 i = 0U; i < BSplineInterpolationBand::DiagonalCount;
        i++)
    {
        double *const diagonal = AllocElements<double>(count);

        memset(diagonal, 0, SizeOf<double>() * count);

        band.Diagonals[i] = diagonal;
    }

    for (U32 row = 0U; row < count; row++) {
        for (U32 i = 0U; i < BSplineInterpolationBand::DiagonalCount; i++) {
            BSplineInterpolationAddTerm(rule, band, row, row + i, weights[i]);
        }
    }

    SolvePentadiagonal(count, band.Diagonals[0], band.Diagonals[1],
        band.Diagonals[2], band.Diagonals[3], band.Diagonals[4], x, x);

    SolvePentadiagonal(count, band.Diagonals[0], band.Diagonals[1],
        band.Diagonals[2], band.Diagonals[3], band.Diagonals[4], y, y);

    for (U32 i = 0U; i < BSplineInterpolationBand::DiagonalCount; i++) {
        Dealloc(band.Diagonals[i]);
    }

    coefficients[0] = FloatPoint(
        BSplineInterpolationOutside(count, x, rule.SecondOutside, true),
        BSplineInterpolationOutside(count, y, rule.SecondOutside, true));

    coefficients[1] = FloatPoint(
        BSplineInterpolationOutside(count, x, rule.FirstOutside, true),
        BSplineInterpolationOutside(count, y, rule.FirstOutside, true));

    for (U32 i = 0U; i < count; i++) {
        coefficients[i + reach] = FloatPoint(x[i], y[i]);
    }

    coefficients[count + 2U] = FloatPoint(
        BSplineInterpolationOutside(count, x, rule.FirstOutside, false),
        BSplineInterpolationOutside(count, y, rule.FirstOutside, false));

    coefficients[count + 3U] = FloatPoint(
        BSplineInterpolationOutside(count, x, rule.SecondOutside, false),
        BSplineInterpolationOutside(count, y, rule.SecondOutside, false));

    // Not used by an open spline, set so that all values are defined.
    coefficients[count + 4U] = coefficients[count + 3U];

    Dealloc(y);
    Dealloc(x);
}
