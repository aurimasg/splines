
#include "GaussLegendre.h"
#include "PolynomialSpan.h"


/*
 * Based on "Fitting cubic Bézier curves" by Raph Levien.
 *
 * https://raphlinus.github.io/curves/2021/03/11/bezier-fitting.html
 */


static constexpr const U32 SpanSampleCount = 24U;
static constexpr const U32 SpanCubicSampleCount = 11U;


static constexpr const double SpanGreatestTurnCosine = 0.96592582628906829;
static constexpr const U32 SpanGreatestTurnDepth = 5U;
static constexpr const U32 SpanGreatestTurnCount = 24U;
static constexpr const U32 SpanGreatestCubicTurnCount = 2U;
static constexpr const U32 SpanGreatestSampleCount = SpanSampleCount + 2U +
    SpanGreatestTurnCount;


static constexpr const U32 SpanGreatestProjectionCount = 6U;
static constexpr const double SpanProjectionPrecision = 1e-6;
static constexpr const double SpanSmallestFraction = 1e-9;


static constexpr const double SpanSmallestArm = 1e-6;
static constexpr const double SpanGreatestArm = 16.0;


static constexpr const U32 SpanGreatestSolvedCount = 4U;
static constexpr const U32 SpanGreatestTurnedCount = 3U;
static constexpr const U32 SpanGreatestArmsCount = SpanGreatestSolvedCount +
    SpanGreatestTurnedCount + 2U;


static constexpr const double SpanGreatestMeasuredError = 64.0;
static constexpr const double SpanUnknownError = DBL_MAX;


static constexpr const U32 SpanGreatestCubicCount = 256U;
static constexpr const U32 SpanGreatestSearchCount = 40U;
static constexpr const double SpanSmallestRange = 1e-6;
static constexpr const double SpanFullError = 0.97;


static constexpr const U32 SpanGreatestImproveCount = 8U;
static constexpr const double SpanSmallestImprovement = 0.005;
static constexpr const U32 SpanWeighingCount = 10U;


static constexpr const double SpanAimedRoot = 0.9975;


static constexpr const U32 SpanGreatestBalanceCount = 4U;
static constexpr const double SpanBalancedRatio = 1.2;


struct SpanFit final {

    FloatPoint Points[4];

    double Begin = 0.0;
    double End = 0.0;

    double Error = SpanUnknownError;
};


struct SpanRange final {

    double Begin = 0.0;
    double End = 0.0;

    U32 Count = 0U;
    U32 TurnCount = 0U;

    FloatPoint Samples[SpanGreatestSampleCount];
    double Positions[SpanGreatestSampleCount];


    FloatPoint StartDerivative;
    FloatPoint StartSecond;
    FloatPoint EndDerivative;
    FloatPoint EndSecond;
};


struct SpanArms final {
    double Start = 0.0;
    double End = 0.0;
};


struct SpanFrame final {

    FloatPoint Start;
    FloatPoint Finish;

    FloatPoint StartTangent;
    FloatPoint EndTangent;

    double Length = 0.0;
};


struct SpanProfile final {
    double Distances[SpanGreatestSampleCount];
    double Found[SpanGreatestSampleCount];
};


static inline double SpanCross(const FloatPoint a, const FloatPoint b) noexcept
{
    return a.X * b.Y - a.Y * b.X;
}


static inline U32 SpanFindPiece(const PolynomialSpan &span,
    double &parameter) noexcept
{
    const U32 last = span.PieceCount - 1U;
    const double scaled = parameter * double(span.PieceCount);

    U32 piece = 0U;

    if (scaled >= 1.0) {
        piece = Min(U32(scaled), last);
    }

    parameter = scaled - double(piece);

    return piece;
}


static void SpanEvaluate(const PolynomialSpan &span, const double parameter,
    FloatPoint &point, FloatPoint &derivative, FloatPoint &second) noexcept
{
    double t = parameter;

    const U32 piece = SpanFindPiece(span, t);
    const FloatPoint *const coefficients = span.Coefficients[piece];
    const double pieceCount = double(span.PieceCount);

    FloatPoint value = coefficients[PolynomialSpan::GreatestDegree];
    FloatPoint slope;
    FloatPoint bend;

    for (U32 i = PolynomialSpan::GreatestDegree; i > 0U; i--) {
        bend = bend * t + slope;
        slope = slope * t + value;
        value = value * t + coefficients[i - 1U];
    }

    point = value;
    derivative = slope * pieceCount;
    second = bend * (2.0 * pieceCount * pieceCount);
}


static FloatPoint SpanFindTangent(const PolynomialSpan &span,
    const FloatPoint derivative, const FloatPoint second, const double side,
    const FloatPoint fallback) noexcept
{
    const double smallest = span.Size * SpanSmallestFraction;
    const double smallestSquared = smallest * smallest;

    if (derivative.LengthSquared() > smallestSquared) {
        return derivative.UnitVector();
    }

    const FloatPoint turned = second * side;

    if (turned.LengthSquared() > smallestSquared) {
        return turned.UnitVector();
    }

    return fallback;
}


static void SpanMeasureMoments(const PolynomialSpan &span, const double begin,
    const double end, const FloatPoint origin, const FloatPoint axis,
    const double scale, double &area, double &moment) noexcept
{
    const double pieceWidth = 1.0 / double(span.PieceCount);

    double areaSum = 0.0;
    double momentSum = 0.0;

    for (U32 piece = 0U; piece < span.PieceCount; piece++) {
        const double low = Max(begin, pieceWidth * double(piece));
        const double high = Min(end, pieceWidth * double(piece + 1U));
        const double width = high - low;

        if (width <= 0.0) {
            continue;
        }

        for (U32 i = 0U; i < 8U; i++) {
            const double parameter = low + width * GaussLegendreX_8[i];

            FloatPoint point;
            FloatPoint derivative;
            FloatPoint second;

            SpanEvaluate(span, parameter, point, derivative, second);

            const FloatPoint offset = point - origin;
            const double along = offset.Dot(axis) * scale;
            const double across = SpanCross(axis, offset) * scale;
            const double speed = derivative.Dot(axis) * scale;
            const double weight = width * GaussLegendreScale_8[i] *
                across * speed;

            areaSum += weight;
            momentSum += weight * along;
        }
    }

    area = areaSum;
    moment = momentSum;
}


static double SpanPolynomialValue(const double *const coefficients,
    const U32 degree, const double x) noexcept
{
    double value = coefficients[degree];

    for (U32 i = degree; i > 0U; i--) {
        value = value * x + coefficients[i - 1U];
    }

    return value;
}


static double SpanFindRootBetween(const double *const coefficients,
    const U32 degree, const double low, const double high,
    const bool lowIsNegative) noexcept
{
    ASSERT(degree >= 1U);
    ASSERT(low < high);

    double below = low;
    double above = high;
    double x = 0.5 * (below + above);

    for (U32 it = 0U; it < 64U; it++) {
        double value = coefficients[degree];
        double slope = 0.0;

        for (U32 i = degree; i > 0U; i--) {
            slope = slope * x + value;
            value = value * x + coefficients[i - 1U];
        }

        if (value == 0.0) {
            return x;
        }

        if ((value < 0.0) == lowIsNegative) {
            below = x;
        } else {
            above = x;
        }

        double next = 0.5 * (below + above);

        if (slope != 0.0) {
            const double newton = x - value / slope;

            if (newton > below and newton < above) {
                next = newton;
            }
        }

        const double change = Abs(next - x);

        x = next;

        if (change <= 1e-15 * (Abs(x) + 1.0)) {
            break;
        }
    }

    return x;
}


static U32 SpanFindRoots(const double *const coefficients, const U32 degree,
    const double low, const double high, double *const roots) noexcept
{
    ASSERT(degree <= 4U);
    ASSERT(low < high);

    if (degree == 0U) {
        return 0U;
    }

    double derivative[4] = {
        0.0,
        0.0,
        0.0,
        0.0
    };

    double turns[4] = {
        0.0,
        0.0,
        0.0,
        0.0
    };

    for (U32 index = 0U; index < degree; index++) {
        derivative[index] = double(index + 1U) * coefficients[index + 1U];
    }

    const U32 turnCount = SpanFindRoots(derivative, degree - 1U, low, high,
        turns);

    U32 count = 0U;
    double previous = low;
    double previousValue = SpanPolynomialValue(coefficients, degree, low);

    for (U32 i = 0U; i <= turnCount; i++) {
        const double next = (i < turnCount) ? turns[i] : high;
        const double nextValue = SpanPolynomialValue(coefficients, degree,
            next);

        if (next > previous) {
            if (nextValue == 0.0) {
                roots[count++] = next;
            } else if (previousValue != 0.0 and
                (previousValue < 0.0) != (nextValue < 0.0))
            {
                roots[count++] = SpanFindRootBetween(coefficients, degree,
                    previous, next, previousValue < 0.0);
            }
        }

        previous = next;
        previousValue = nextValue;
    }

    ASSERT(count <= degree);

    return count;
}


static U32 SpanAddArms(const double startArm, const double *const numerator,
    const double *const denominator, SpanArms *const arms,
    const U32 count) noexcept
{
    const double above = numerator[0] + numerator[1] * startArm;
    const double below = denominator[0] + denominator[1] * startArm;

    if (Abs(below) <= Abs(above) / SpanGreatestArm) {
        return 0U;
    }

    const double endArm = above / below;

    if (endArm < SpanSmallestArm) {
        return 0U;
    }

    // Kept in increasing order of the sum of arms. The first cubic curve
    // to be measured is then the one most likely to be right, and the
    // others are quickly found to be worse.
    const double sum = startArm + endArm;

    U32 position = count;

    while (position > 0U and
        arms[position - 1U].Start + arms[position - 1U].End > sum)
    {
        arms[position] = arms[position - 1U];
        position--;
    }

    arms[position].Start = startArm;
    arms[position].End = endArm;

    return 1U;
}


static U32 SpanSolveArms(const double c0, const double s0, const double c1,
    const double s1, const double area, const double moment,
    SpanArms *const arms, U32 &turnedCount) noexcept
{
    const double s01 = s0 * c1 + c0 * s1;

    // b = numerator / denominator.
    const double numerator[2] = {
        -(10.0 / 3.0) * area,
        s0
    };

    const double denominator[2] = {
        -s1,
        0.5 * s01
    };

    // Products that remove b from the moment equation after it is multiplied
    // by square of denominator.
    const double squaredDenominator[3] = {
        denominator[0] * denominator[0],
        2.0 * denominator[0] * denominator[1],
        denominator[1] * denominator[1]
    };

    const double mixed[3] = {
        numerator[0] * denominator[0],
        numerator[0] * denominator[1] + numerator[1] * denominator[0],
        numerator[1] * denominator[1]
    };

    const double squaredNumerator[3] = {
        numerator[0] * numerator[0],
        2.0 * numerator[0] * numerator[1],
        numerator[1] * numerator[1]
    };

    // Terms of the moment equation without b, with b and with b squared,
    // each a polynomial of a.
    const double free[3] = {
        -moment,
        (17.0 / 140.0) * s0,
        (3.0 / 56.0) * c0 * s0
    };

    const double linear[3] = {
        (5.0 / 28.0) * s1,
        -(3.0 / 280.0) * (3.0 * c0 * s1 + 11.0 * c1 * s0),
        -(9.0 / 280.0) * c0 * s01
    };

    const double squared[2] = {
        -(3.0 / 56.0) * c1 * s1,
        (9.0 / 280.0) * c1 * s01
    };

    double quartic[5] = {
        0.0,
        0.0,
        0.0,
        0.0,
        0.0
    };

    // i = 0, j = 0.
    quartic[0] += free[0] * squaredDenominator[0] + linear[0] * mixed[0];

    // i = 0, j = 1.
    quartic[1] += free[0] * squaredDenominator[1] + linear[0] * mixed[1];

    // i = 0, j = 2.
    quartic[2] += free[0] * squaredDenominator[2] + linear[0] * mixed[2];

    // i = 1, j = 0.
    quartic[1] += free[1] * squaredDenominator[0] + linear[1] * mixed[0];

    // i = 1, j = 1.
    quartic[2] += free[1] * squaredDenominator[1] + linear[1] * mixed[1];

    // i = 1, j = 2.
    quartic[3] += free[1] * squaredDenominator[2] + linear[1] * mixed[2];

    // i = 2, j = 0.
    quartic[2] += free[2] * squaredDenominator[0] + linear[2] * mixed[0];

    // i = 2, j = 1.
    quartic[3] += free[2] * squaredDenominator[1] + linear[2] * mixed[1];

    // i = 2, j = 2.
    quartic[4] += free[2] * squaredDenominator[2] + linear[2] * mixed[2];

    quartic[0] += squared[0] * squaredNumerator[0];
    quartic[1] += squared[0] * squaredNumerator[1];
    quartic[2] += squared[0] * squaredNumerator[2];
    quartic[1] += squared[1] * squaredNumerator[0];
    quartic[2] += squared[1] * squaredNumerator[1];
    quartic[3] += squared[1] * squaredNumerator[2];

    double roots[4] = {
        0.0,
        0.0,
        0.0,
        0.0
    };

    const U32 rootCount = SpanFindRoots(quartic, 4U, SpanSmallestArm,
        SpanGreatestArm, roots);

    U32 count = 0U;

    for (U32 index = 0U; index < rootCount; index++) {
        count += SpanAddArms(roots[index], numerator, denominator, arms,
            count);
    }

    const double slope[4] = {
        quartic[1],
        2.0 * quartic[2],
        3.0 * quartic[3],
        4.0 * quartic[4]
    };

    const U32 turnCount = SpanFindRoots(slope, 3U, SpanSmallestArm,
        SpanGreatestArm, roots);

    U32 turned = 0U;

    for (U32 index = 0U; index < turnCount; index++) {
        turned += SpanAddArms(roots[index], numerator, denominator,
            arms + count, turned);
    }

    turnedCount = turned;

    return count;
}


struct SpanCubic final {
    FloatPoint Coefficients[4];
};


static SpanCubic SpanMakeCubic(const FloatPoint *const points) noexcept
{
    const FloatPoint first = points[1] - points[0];
    const FloatPoint second = points[2] - points[1];
    const FloatPoint third = points[3] - points[2];

    SpanCubic cubic;

    cubic.Coefficients[0] = points[0];
    cubic.Coefficients[1] = first * 3.0;
    cubic.Coefficients[2] = (second - first) * 3.0;
    cubic.Coefficients[3] = third - second * 2.0 + first;

    return cubic;
}


static inline FloatPoint SpanEvaluateCubic(const SpanCubic &cubic,
    const double t, FloatPoint &derivative, FloatPoint &second) noexcept
{
    const FloatPoint *const c = cubic.Coefficients;

    second = c[3] * (6.0 * t) + c[2] * 2.0;
    derivative = (c[3] * (3.0 * t) + c[2] * 2.0) * t + c[1];

    return ((c[3] * t + c[2]) * t + c[1]) * t + c[0];
}


static inline double SpanProjectionStep(const FloatPoint offset,
    const FloatPoint derivative, const FloatPoint second,
    const double speedSquared) noexcept
{
    const double turn = Max(-offset.Dot(second), 0.0);

    return offset.Dot(derivative) / (speedSquared + turn);
}


static double SpanProjectToCubic(const SpanCubic &cubic,
    const FloatPoint sample, double &t) noexcept
{
    FloatPoint offset;
    FloatPoint derivative;

    for (U32 it = 0U; ; it++) {
        FloatPoint second;

        const FloatPoint point = SpanEvaluateCubic(cubic, t, derivative,
            second);

        offset = sample - point;

        const double speedSquared = derivative.LengthSquared();

        if (it == SpanGreatestProjectionCount or
            speedSquared <= 0.0)
        {
            break;
        }

        const double next = Clamp(t + SpanProjectionStep(offset, derivative,
            second, speedSquared), 0.0, 1.0);
        const double change = next - t;

        t = next;

        if (Abs(change) < SpanProjectionPrecision) {
            // The last step is short enough for the point to be moved along
            // the derivative, without evaluating the cubic curve again.
            offset = offset - derivative * change;

            break;
        }
    }

    const double distance = offset.Length();

    return SpanCross(derivative, offset) < 0.0 ? -distance : distance;
}


static double SpanProjectToSpan(const PolynomialSpan &span,
    const SpanRange &range, const FloatPoint sample,
    double &parameter) noexcept
{
    const double precision = SpanProjectionPrecision *
        (range.End - range.Begin);

    FloatPoint offset;

    for (U32 it = 0U; ; it++) {
        FloatPoint point;
        FloatPoint derivative;
        FloatPoint second;

        SpanEvaluate(span, parameter, point, derivative, second);

        offset = sample - point;

        const double speedSquared = derivative.LengthSquared();

        if (it == SpanGreatestProjectionCount or
            speedSquared <= 0.0)
        {
            break;
        }

        const double next = Clamp(parameter + SpanProjectionStep(offset,
            derivative, second, speedSquared), range.Begin, range.End);
        const double change = next - parameter;

        parameter = next;

        if (Abs(change) < precision) {
            offset = offset - derivative * change;

            break;
        }
    }

    return offset.LengthSquared();
}


static double SpanMeasureSamples(const PolynomialSpan &span,
    const SpanRange &range, const FloatPoint *const points,
    const double limit, SpanProfile &profile) noexcept
{
    ASSERT(range.Count >= 2U);

    const SpanCubic cubic = SpanMakeCubic(points);
    const U32 last = range.Count - 1U;

    double *const distances = profile.Distances;
    double *const found = profile.Found;

    distances[0] = 0.0;
    distances[last] = 0.0;
    found[0] = 0.0;
    found[last] = 1.0;

    double greatest = 0.0;
    double rate = 1.0;

    for (U32 i = 1U; i < last; i++) {
        const double step = range.Positions[i] -
            range.Positions[i - 1U];

        double t = Min(found[i - 1U] + rate * step, 1.0);

        const double distance = SpanProjectToCubic(cubic,
            range.Samples[i], t);

        if (Abs(distance) > limit) {
            return SpanUnknownError;
        }

        distances[i] = distance;
        found[i] = t;
        greatest = Max(greatest, Abs(distance));
        rate = Max(t - found[i - 1U], 0.0) / step;
    }

    for (U32 i = 1U; i < last; i++) {
        const double sign = distances[i] < 0.0 ? -1.0 : 1.0;
        const double middle = distances[i] * sign;
        const double back = range.Positions[i] -
            range.Positions[i - 1U];
        const double ahead = range.Positions[i + 1U] -
            range.Positions[i];

        // Slopes of the distance to the point and from it.
        const double rise = (middle - distances[i - 1U] * sign) / back;
        const double fall = (middle - distances[i + 1U] * sign) / ahead;
        const double bend = rise + fall;

        if (rise < 0.0 or fall < 0.0 or bend <= 0.0) {
            continue;
        }

        // Top of parabola, as a shift from the point and as a height
        // above it. Tops that cannot be the furthest are not measured.
        const double lean = rise * ahead - fall * back;
        const double shift = 0.5 * lean / bend;
        const double height = 0.25 * lean * lean / (bend * (back + ahead));

        if (middle + height <= greatest) {
            continue;
        }

        const double position = range.Positions[i] + shift;
        const double parameter = range.Begin +
            (range.End - range.Begin) * position;
        const U32 from = shift < 0.0 ? i - 1U : i;
        const double slope = (found[from + 1U] - found[from]) /
            (range.Positions[from + 1U] - range.Positions[from]);

        FloatPoint sample;
        FloatPoint derivative;
        FloatPoint second;

        SpanEvaluate(span, parameter, sample, derivative, second);

        double t = Clamp(found[i] + slope * shift, 0.0, 1.0);

        const double distance = Abs(SpanProjectToCubic(cubic, sample, t));

        if (distance > limit) {
            return SpanUnknownError;
        }

        greatest = Max(greatest, distance);
    }

    return greatest;
}


static U32 SpanFindCubicSamples(const SpanCubic &cubic,
    double *const parameters) noexcept
{
    const FloatPoint *const c = cubic.Coefficients;

    const double slope[4] = {
        2.0 * c[1].Dot(c[2]),
        6.0 * c[1].Dot(c[3]) + 4.0 * c[2].Dot(c[2]),
        18.0 * c[2].Dot(c[3]),
        18.0 * c[3].Dot(c[3])
    };

    double roots[3] = {
        0.0,
        0.0,
        0.0
    };

    double turns[3] = {
        0.0,
        0.0,
        0.0
    };

    const U32 rootCount = SpanFindRoots(slope, 3U, 0.0, 1.0, roots);

    U32 turnCount = 0U;

    for (U32 i = 0U; i < rootCount; i++) {
        const double t = roots[i];
        const double rising = slope[1] +
            (2.0 * slope[2] + 3.0 * slope[3] * t) * t;

        if (t > 0.0 and t < 1.0 and rising > 0.0) {
            turns[turnCount++] = t;
        }
    }

    ASSERT(turnCount <= SpanGreatestCubicTurnCount);

    U32 count = 0U;
    U32 turn = 0U;

    for (U32 i = 1U; i <= SpanCubicSampleCount; i++) {
        const double t = double(i) / double(SpanCubicSampleCount + 1U);

        while (turn < turnCount and turns[turn] <= t) {
            if (turns[turn] < t) {
                parameters[count++] = turns[turn];
            }

            turn++;
        }

        parameters[count++] = t;
    }

    while (turn < turnCount) {
        parameters[count++] = turns[turn++];
    }

    return count;
}


static double SpanMeasureCubic(const PolynomialSpan &span,
    const SpanRange &range, const FloatPoint *const points,
    const SpanProfile &profile, const double limit) noexcept
{
    ASSERT(range.Count >= 2U);

    const SpanCubic cubic = SpanMakeCubic(points);
    const double limitSquared = limit * limit;
    const double width = range.End - range.Begin;

    double parameters[SpanCubicSampleCount + SpanGreatestCubicTurnCount];

    const U32 count = SpanFindCubicSamples(cubic, parameters);

    double greatestSquared = 0.0;

    // Index of the first of two neighbouring points of the range that have
    // the point of the cubic curve between the points found for them.
    U32 from = 0U;

    for (U32 i = 0U; i < count; i++) {
        const double t = parameters[i];

        while (from + 2U < range.Count and profile.Found[from + 1U] < t) {
            from++;
        }

        const double low = profile.Found[from];
        const double high = profile.Found[from + 1U];
        const double share = (high > low) ?
            Clamp((t - low) / (high - low), 0.0, 1.0) : 0.5;
        const double position = range.Positions[from] + share *
            (range.Positions[from + 1U] - range.Positions[from]);

        FloatPoint derivative;
        FloatPoint second;

        const FloatPoint sample = SpanEvaluateCubic(cubic, t, derivative,
            second);

        double parameter = range.Begin + width * position;

        const double squared = SpanProjectToSpan(span, range, sample,
            parameter);

        if (squared > limitSquared) {
            return SpanUnknownError;
        }

        greatestSquared = Max(greatestSquared, squared);
    }

    return Sqrt(greatestSquared);
}


/**
 * Measures a cubic curve against a range of the span and keeps it if it is
 * nearer to the range than the cubic curve already kept.
 *
 * @param profile Receives the distances at the points of the range when the
 * cubic curve is kept.
 *
 * @return True when the cubic curve is kept.
 */
static bool SpanTryCubic(const PolynomialSpan &span, const SpanRange &range,
    const FloatPoint *const points, const double limit, SpanFit &fit,
    SpanProfile &profile) noexcept
{
    const double bound = Min(fit.Error, limit);

    SpanProfile measured;

    double error = SpanMeasureSamples(span, range, points, bound, measured);

    if (error < bound) {
        const double back = SpanMeasureCubic(span, range, points, measured,
            bound);

        error = Max(error, back);
    }

    if (error >= fit.Error) {
        return false;
    }

    fit.Error = error;

    fit.Points[0] = points[0];
    fit.Points[1] = points[1];
    fit.Points[2] = points[2];
    fit.Points[3] = points[3];

    for (U32 i = 0U; i < range.Count; i++) {
        profile.Distances[i] = measured.Distances[i];
        profile.Found[i] = measured.Found[i];
    }

    return true;
}


static inline void SpanMakePoints(const SpanFrame &frame, const SpanArms arms,
    FloatPoint *const points) noexcept
{
    points[0] = frame.Start;
    points[1] = frame.Start + frame.StartTangent * (arms.Start * frame.Length);
    points[2] = frame.Finish - frame.EndTangent * (arms.End * frame.Length);
    points[3] = frame.Finish;
}


static void SpanImproveArms(const PolynomialSpan &span,
    const SpanRange &range, const SpanFrame &frame, const double tolerance,
    const double limit, SpanArms &arms, SpanProfile &profile,
    SpanFit &fit) noexcept
{
    const U32 last = range.Count - 1U;

    for (U32 it = 0U; it < SpanGreatestImproveCount; it++) {
        const SpanCubic cubic = SpanMakeCubic(fit.Points);
        const double previousError = fit.Error;

        double startSlopes[SpanGreatestSampleCount];
        double endSlopes[SpanGreatestSampleCount];
        double weights[SpanGreatestSampleCount];

        for (U32 i = 1U; i < last; i++) {
            const double t = profile.Found[i];

            FloatPoint derivative;
            FloatPoint second;

            SpanEvaluateCubic(cubic, t, derivative, second);

            const double speed = derivative.Length();

            startSlopes[i] = 0.0;
            endSlopes[i] = 0.0;
            weights[i] = 1.0;

            if (speed > 0.0) {
                const double reach = 3.0 * t * (1.0 - t) * frame.Length /
                    speed;

                startSlopes[i] = (t - 1.0) * reach *
                    SpanCross(derivative, frame.StartTangent);
                endSlopes[i] = t * reach *
                    SpanCross(derivative, frame.EndTangent);
            }
        }

        SpanArms change;

        for (U32 pass = 0U; pass < SpanWeighingCount; pass++) {
            double startSquared = 0.0;
            double endSquared = 0.0;
            double product = 0.0;
            double startDistance = 0.0;
            double endDistance = 0.0;

            for (U32 index = 1U; index < last; index++) {
                const double startSlope = weights[index] * startSlopes[index];
                const double endSlope = weights[index] * endSlopes[index];

                startSquared += startSlope * startSlopes[index];
                endSquared += endSlope * endSlopes[index];
                product += startSlope * endSlopes[index];
                startDistance += startSlope * profile.Distances[index];
                endDistance += endSlope * profile.Distances[index];
            }

            // A little is added so that there is always one solution.
            const double added = 1e-9 * (startSquared + endSquared);

            startSquared += added;
            endSquared += added;

            const double determinant = startSquared * endSquared -
                product * product;

            if (determinant <= 0.0) {
                break;
            }

            change.Start = (product * endDistance -
                endSquared * startDistance) / determinant;
            change.End = (product * startDistance -
                startSquared * endDistance) / determinant;

            double greatest = 0.0;

            for (U32 index = 1U; index < last; index++) {
                const double left = profile.Distances[index] +
                    startSlopes[index] * change.Start +
                    endSlopes[index] * change.End;

                weights[index] *= Abs(left);

                greatest = Max(greatest, weights[index]);
            }

            if (greatest <= 0.0) {
                break;
            }

            for (U32 index = 1U; index < last; index++) {
                weights[index] /= greatest;
            }
        }

        if (change.Start == 0.0 and change.End == 0.0) {
            break;
        }

        bool kept = false;
        double share = 1.0;

        for (U32 attempt = 0U; attempt < 3U and !kept; attempt++) {
            SpanArms tried;

            tried.Start = Clamp(arms.Start + change.Start * share,
                0.25 * arms.Start, Min(4.0 * arms.Start + 0.1,
                SpanGreatestArm));
            tried.End = Clamp(arms.End + change.End * share,
                0.25 * arms.End, Min(4.0 * arms.End + 0.1,
                SpanGreatestArm));

            FloatPoint points[4];

            SpanMakePoints(frame, tried, points);

            if (SpanTryCubic(span, range, points, limit, fit, profile)) {
                arms = tried;
                kept = true;
            }

            share *= 0.5;
        }

        if (!kept or fit.Error < SpanFullError * tolerance or
            fit.Error > previousError * (1.0 - SpanSmallestImprovement))
        {
            break;
        }
    }
}


static inline void SpanAddSample(SpanRange &range, const double position,
    const FloatPoint point) noexcept
{
    ASSERT(range.Count < SpanGreatestSampleCount);

    range.Positions[range.Count] = position;
    range.Samples[range.Count] = point;
    range.Count++;
}


static void SpanAddTurnSamples(const PolynomialSpan &span, SpanRange &range,
    const double before, const FloatPoint beforeDerivative,
    const double after, const FloatPoint afterDerivative,
    const U32 depth) noexcept
{
    if (depth == 0U or range.TurnCount >= SpanGreatestTurnCount) {
        return;
    }

    const double along = beforeDerivative.Dot(afterDerivative);
    const double lengths = beforeDerivative.LengthSquared() *
        afterDerivative.LengthSquared();
    const double limit = SpanGreatestTurnCosine * SpanGreatestTurnCosine;

    if (along >= 0.0 and along * along >= limit * lengths) {
        return;
    }

    const double middle = 0.5 * (before + after);
    const double parameter = range.Begin + (range.End - range.Begin) * middle;

    FloatPoint point;
    FloatPoint derivative;
    FloatPoint second;

    SpanEvaluate(span, parameter, point, derivative, second);

    SpanAddTurnSamples(span, range, before, beforeDerivative, middle,
        derivative, depth - 1U);

    if (range.TurnCount < SpanGreatestTurnCount) {
        range.TurnCount++;

        SpanAddSample(range, middle, point);
    }

    SpanAddTurnSamples(span, range, middle, derivative, after,
        afterDerivative, depth - 1U);
}


static void SpanSampleRange(const PolynomialSpan &span, const double begin,
    const double end, SpanRange &range) noexcept
{
    static constexpr const U32 last = SpanSampleCount + 1U;

    const double width = end - begin;

    range.Begin = begin;
    range.End = end;
    range.Count = 0U;
    range.TurnCount = 0U;

    double previousPosition = 0.0;

    FloatPoint previousDerivative;

    for (U32 i = 0U; i <= last; i++) {
        const double position = (i == last) ? 1.0 :
            double(i) / double(last);

        FloatPoint point;
        FloatPoint derivative;
        FloatPoint second;

        SpanEvaluate(span, begin + width * position, point, derivative,
            second);

        if (i == 0U) {
            range.StartDerivative = derivative;
            range.StartSecond = second;
        } else {
            SpanAddTurnSamples(span, range, previousPosition,
                previousDerivative, position, derivative,
                SpanGreatestTurnDepth);
        }

        SpanAddSample(range, position, point);

        range.EndDerivative = derivative;
        range.EndSecond = second;

        previousPosition = position;
        previousDerivative = derivative;
    }
}


static SpanFit SpanFitRange(const PolynomialSpan &span, const double begin,
    const double end, const double tolerance) noexcept
{
    ASSERT(begin >= 0.0);
    ASSERT(end > begin);
    ASSERT(end <= 1.0);

    const double width = end - begin;

    SpanRange range;

    SpanSampleRange(span, begin, end, range);

    const FloatPoint chord = range.Samples[range.Count - 1U] -
        range.Samples[0];
    const FloatPoint third = chord * (1.0 / 3.0);
    const double limit = tolerance * SpanGreatestMeasuredError;

    SpanFrame frame;

    frame.Start = range.Samples[0];
    frame.Finish = range.Samples[range.Count - 1U];
    frame.Length = chord.Length();

    const FloatPoint straight[4] = {
        frame.Start,
        frame.Start + third,
        frame.Finish - third,
        frame.Finish
    };

    SpanFit fit;
    SpanProfile profile;

    fit.Begin = begin;
    fit.End = end;

    for (U32 index = 0U; index < 4U; index++) {
        fit.Points[index] = straight[index];
    }

    // A chord this short has no direction.
    if (frame.Length <= span.Size * SpanSmallestFraction) {
        SpanTryCubic(span, range, straight, limit, fit, profile);

        return fit;
    }

    const double scale = 1.0 / frame.Length;
    const FloatPoint axis = chord * scale;

    frame.StartTangent = SpanFindTangent(span, range.StartDerivative,
        range.StartSecond, 1.0, axis);
    frame.EndTangent = SpanFindTangent(span, range.EndDerivative,
        range.EndSecond, -1.0, axis);

    const double c0 = frame.StartTangent.Dot(axis);
    const double s0 = SpanCross(axis, frame.StartTangent);
    const double c1 = frame.EndTangent.Dot(axis);
    const double s1 = SpanCross(frame.EndTangent, axis);

    double area = 0.0;
    double moment = 0.0;

    SpanMeasureMoments(span, begin, end, frame.Start, axis, scale, area,
        moment);

    SpanArms arms[SpanGreatestArmsCount];

    U32 turnedCount = 0U;

    const U32 solvedCount = SpanSolveArms(c0, s0, c1, s1, area, moment, arms,
        turnedCount);

    const U32 count = solvedCount + turnedCount + 2U;
    const double reach = width * scale / 3.0;

    arms[count - 2U].Start = Min(range.StartDerivative.Length() * reach,
        SpanGreatestArm);
    arms[count - 2U].End = Min(range.EndDerivative.Length() * reach,
        SpanGreatestArm);
    arms[count - 1U].Start = 1.0 / 3.0;
    arms[count - 1U].End = 1.0 / 3.0;

    SpanArms k;

    bool kept = false;

    for (U32 i = 0U; i < count; i++) {
        if (i >= solvedCount and fit.Error <= tolerance) {
            break;
        }

        FloatPoint points[4];

        SpanMakePoints(frame, arms[i], points);

        if (SpanTryCubic(span, range, points, limit, fit, profile)) {
            k = arms[i];
            kept = true;
        }
    }

    if (kept and fit.Error >= SpanFullError * tolerance) {
        SpanImproveArms(span, range, frame, tolerance, limit, k, profile,
            fit);
    }

    if (fit.Error > tolerance) {
        SpanTryCubic(span, range, straight, limit, fit, profile);
    }

    return fit;
}


static inline double SpanSixthRoot(const double value) noexcept
{
    return pow(Max(value, 0.0), 1.0 / 6.0);
}


static SpanFit SpanFitLongestRange(const PolynomialSpan &span,
    const double begin, const double tolerance, const SpanFit &whole) noexcept
{
    ASSERT(begin < 1.0);
    ASSERT(whole.Error > tolerance);

    SpanFit best;

    bool isFound = false;
    double low = begin;
    double lowRoot = 0.0;
    double high = whole.End;
    double highError = whole.Error;

    for (U32 it = 0U; it < SpanGreatestSearchCount; it++) {
        const double width = high - low;

        if (width <= SpanSmallestRange) {
            break;
        }

        if (isFound and width <= 1e-3 * (low - begin)) {
            break;
        }

        double share = 0.5;

        if (highError < SpanUnknownError and it % 3U != 2U and
            tolerance > 0.0)
        {
            const double highRoot = SpanSixthRoot(highError / tolerance);

            share = (SpanAimedRoot - lowRoot) / (highRoot - lowRoot);
        }

        const double end = low + width * Clamp(share, 0.05, 0.95);
        const SpanFit fit = SpanFitRange(span, begin, end, tolerance);

        if (fit.Error <= tolerance) {
            best = fit;
            isFound = true;
            low = end;
            lowRoot = (tolerance > 0.0) ?
                SpanSixthRoot(fit.Error / tolerance) : 0.0;

            if (fit.Error >= SpanFullError * tolerance) {
                break;
            }
        } else {
            high = end;
            highError = fit.Error;
        }
    }

    if (isFound) {
        return best;
    }

    const double end = Min(begin + SpanSmallestRange, whole.End);

    if (end >= whole.End) {
        return whole;
    }

    return SpanFitRange(span, begin, end, tolerance);
}


static void SpanBalance(const PolynomialSpan &span, const double tolerance,
    SpanFit *const fits, const U32 count) noexcept
{
    ASSERT(count >= 2U);
    ASSERT(count <= SpanGreatestCubicCount);

    SpanFit trial[SpanGreatestCubicCount];

    double changes[SpanGreatestCubicCount];

    const double begin = fits[0].Begin;
    const double total = fits[count - 1U].End - begin;

    for (U32 it = 0U; it < SpanGreatestBalanceCount; it++) {
        double least = fits[0].Error;
        double greatest = fits[0].Error;

        for (U32 i = 1U; i < count; i++) {
            least = Min(least, fits[i].Error);
            greatest = Max(greatest, fits[i].Error);
        }

        if (greatest <= least * SpanBalancedRatio or greatest <= 0.0 or
            greatest > tolerance)
        {
            break;
        }

        double sum = 0.0;

        for (U32 i = 0U; i < count; i++) {
            const double root = SpanSixthRoot(fits[i].Error / greatest);
            const double width = fits[i].End - fits[i].Begin;

            changes[i] = width / Clamp(root, 0.5, 2.0);

            sum += changes[i];
        }

        for (U32 i = 0U; i < count; i++) {
            const double width = fits[i].End - fits[i].Begin;

            changes[i] = changes[i] * (total / sum) - width;
        }

        bool kept = false;
        double share = 1.0;

        for (U32 attempt = 0U; attempt < 3U and !kept; attempt++) {
            double trialGreatest = 0.0;
            double join = begin;

            for (U32 i = 0U; i < count; i++) {
                const bool last = i + 1U == count;
                const double width = fits[i].End - fits[i].Begin +
                    changes[i] * share;
                const double end = last ? begin + total :
                    Min(join + width, begin + total);

                if (end <= join) {
                    trialGreatest = SpanUnknownError;

                    break;
                }

                trial[i] = SpanFitRange(span, join, end, tolerance);
                trialGreatest = Max(trialGreatest, trial[i].Error);

                // Not better, the rest is not needed.
                if (trialGreatest >= greatest) {
                    break;
                }

                join = end;
            }

            kept = trialGreatest < greatest;
            share *= 0.5;
        }

        if (!kept) {
            break;
        }

        for (U32 index = 0U; index < count; index++) {
            fits[index] = trial[index];
        }
    }
}


PolynomialSpan::PolynomialSpan(const FloatPoint start, const FloatPoint end,
    const U32 pieceCount) noexcept
:   Start(start),
    End(end),
    PieceCount(pieceCount)
{
    ASSERT(pieceCount >= 1U);
    ASSERT(pieceCount <= GreatestPieceCount);
}


void PolynomialSpan::SetPiece(const U32 index, const U32 degree,
    const FloatPoint *const points) noexcept
{
    ASSERT(index < PieceCount);
    ASSERT(degree >= 1U);
    ASSERT(degree <= GreatestDegree);
    ASSERT(points != nullptr);

    FloatPoint differences[GreatestDegree + 1U];

    for (U32 position = 0U; position <= degree; position++) {
        const FloatPoint point = points[position] - Start;

        ASSERT(NumberIsFinite(point.X));
        ASSERT(NumberIsFinite(point.Y));

        differences[position] = point;

        Size = Max(Size, point.Length());
    }

    double binomial = 1.0;

    Coefficients[index][0] = differences[0];

    for (U32 order = 1U; order <= GreatestDegree; order++) {
        if (order > degree) {
            Coefficients[index][order] = FloatPoint();

            continue;
        }

        for (U32 position = degree; position >= order; position--) {
            differences[position] = differences[position] -
                differences[position - 1U];
        }

        binomial = binomial * double(degree + 1U - order) / double(order);

        Coefficients[index][order] = differences[order] * binomial;
    }
}


void PolynomialSpan::AppendCubics(const double tolerance,
    CurveArray<CubicCurve> &curves) const noexcept
{
    ASSERT(tolerance > 0.0);
    ASSERT(curves.GetPointCount() > 0U);

    const double smallest = Size * SpanSmallestFraction;
    const double allowed = (tolerance > smallest) ? tolerance : smallest;

    SpanFit fits[SpanGreatestCubicCount];

    U32 count = 0U;
    double begin = 0.0;

    while (begin < 1.0) {
        SpanFit fit = SpanFitRange(*this, begin, 1.0, allowed);

        const bool isLastAllowed = count + 1U == SpanGreatestCubicCount;

        if (fit.Error > allowed and !isLastAllowed) {
            fit = SpanFitLongestRange(*this, begin, allowed, fit);
        }

        fits[count++] = fit;

        begin = fit.End;
    }

    if (count >= 2U) {
        SpanBalance(*this, allowed, fits, count);
    }

    for (U32 i = 0U; i < count; i++) {
        const bool last = i + 1U == count;

        const FloatPoint *const points = fits[i].Points;
        const FloatPoint end = last ? End : Start + points[3];

        curves.CurveTo(Start + points[1], Start + points[2], end);
    }
}
