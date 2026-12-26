
#include "LinearSolver.h"


void SolveTridiagonal(const U32 count, const double *const a,
    const double *const b, const double *const c, const double *const d,
    double *const x) noexcept
{
    ASSERT(count >= 2U);

    ASSERT(a != nullptr);
    ASSERT(b != nullptr);
    ASSERT(c != nullptr);
    ASSERT(d != nullptr);
    ASSERT(x != nullptr);

    // Forward sweep.
    //
    // It writes the superdiagonal and the right side of the eliminated system
    // to their own arrays, thus x can share memory with the inputs - x is
    // written only after the sweep.
    static constexpr U32 StackCapacity = 64U;
    double stackBuf[StackCapacity * 2U];
    double *const heapBuf = (count > StackCapacity)
        ? AllocElements<double>(Size_t(count) * 2U)
        : nullptr;
    double *const superdiagonal = heapBuf ? heapBuf : stackBuf;
    double *const rightSide = superdiagonal + count;

    double previousSuperdiagonal = c[0] / b[0];
    double previousRightSide = d[0] / b[0];

    superdiagonal[0] = previousSuperdiagonal;
    rightSide[0] = previousRightSide;

    for (U32 index = 1U; index < count; index++) {
        const double denominator = b[index] - a[index] * previousSuperdiagonal;

        previousSuperdiagonal = c[index] / denominator;
        previousRightSide = (d[index] - a[index] * previousRightSide) /
            denominator;

        superdiagonal[index] = previousSuperdiagonal;
        rightSide[index] = previousRightSide;
    }

    // Back substitution from the last equation.
    double previousSolution = previousRightSide;

    x[count - 1U] = previousSolution;

    for (U32 index = count - 1U; index > 0U; index--) {
        const U32 previous = index - 1U;

        previousSolution = rightSide[previous] -
            superdiagonal[previous] * previousSolution;

        x[previous] = previousSolution;
    }

    if (heapBuf) {
        Dealloc(heapBuf);
    }
}


void SolveTridiagonalCyclic(const U32 count, const double *const a,
    const double *const b, const double *const c, const double *const d,
    double *const x) noexcept
{
    ASSERT(count >= 2U);

    ASSERT(a != nullptr);
    ASSERT(b != nullptr);
    ASSERT(c != nullptr);
    ASSERT(d != nullptr);
    ASSERT(x != nullptr);

    const U32 last = count - 1U;

    // With two equations each cyclic link joins the same two unknowns as the
    // diagonal next to it, thus the links fold into the subdiagonal and the
    // superdiagonal.
    if (count == 2U) {
        const double subdiagonal[2] = {
            0.0,
            a[1] + c[1]
        };

        const double superdiagonal[2] = {
            a[0] + c[0],
            0.0
        };

        SolveTridiagonal(2U, subdiagonal, b, superdiagonal, d, x);

        return;
    }

    const double firstSubdiagonal = a[0];
    const double lastSuperdiagonal = c[last];

    // Without cyclic links the system is plain tridiagonal.
    if (FuzzyIsZero(firstSubdiagonal) and FuzzyIsZero(lastSuperdiagonal)) {
        SolveTridiagonal(count, a, b, c, d, x);

        return;
    }

    // Sherman-Morrison. The cyclic links are a rank one update of a
    // tridiagonal matrix with a modified diagonal. The update vector is
    // solved in place of a right side, and the two solutions combine.
    double *const update = AllocElements<double>(count);
    double *const diagonal = AllocElements<double>(count);

    memcpy(diagonal, b, SizeOf<double>() * count);

    diagonal[0] -= firstSubdiagonal;
    diagonal[last] -= lastSuperdiagonal;

    memset(update, 0, SizeOf<double>() * count);

    update[0] = firstSubdiagonal;
    update[last] = lastSuperdiagonal;

    SolveTridiagonal(count, a, diagonal, c, update, update);
    SolveTridiagonal(count, a, diagonal, c, d, x);

    const double factor = (x[0] + x[last]) / (1.0 + update[0] + update[last]);

    for (U32 index = 0U; index < count; index++) {
        x[index] -= factor * update[index];
    }

    Dealloc(diagonal);
    Dealloc(update);
}


void SolvePentadiagonal(const U32 count, const double *const a,
    const double *const b, const double *const c, const double *const d,
    const double *const e, const double *const r, double *const x) noexcept
{
    ASSERT(count >= 1U);

    ASSERT(a != nullptr);
    ASSERT(b != nullptr);
    ASSERT(c != nullptr);
    ASSERT(d != nullptr);
    ASSERT(e != nullptr);
    ASSERT(r != nullptr);
    ASSERT(x != nullptr);

    // Forward sweep.
    //
    // Changes the first subdiagonal, the main diagonal, the first
    // superdiagonal and the right side, thus they are copied and x can share
    // memory with the inputs - x is written only after the sweep.
    double *const subdiagonal = AllocElements<double>(count);
    double *const diagonal = AllocElements<double>(count);
    double *const superdiagonal = AllocElements<double>(count);
    double *const rightSide = AllocElements<double>(count);

    memcpy(subdiagonal, b, SizeOf<double>() * count);
    memcpy(diagonal, c, SizeOf<double>() * count);
    memcpy(superdiagonal, d, SizeOf<double>() * count);
    memcpy(rightSide, r, SizeOf<double>() * count);

    for (U32 index = 0U; index + 1U < count; index++) {
        const U32 next = index + 1U;
        const U32 afterNext = index + 2U;
        const bool hasAfterNext = afterNext < count;
        const double pivot = diagonal[index];
        const double nextFactor = subdiagonal[next] / pivot;

        diagonal[next] -= nextFactor * superdiagonal[index];
        rightSide[next] -= nextFactor * rightSide[index];

        if (hasAfterNext) {
            const double afterNextFactor = a[afterNext] / pivot;

            superdiagonal[next] -= nextFactor * e[index];
            subdiagonal[afterNext] -= afterNextFactor * superdiagonal[index];
            diagonal[afterNext] -= afterNextFactor * e[index];
            rightSide[afterNext] -= afterNextFactor * rightSide[index];
        }
    }

    // Back substitution from the last equation. Second superdiagonal is
    // read before x is written at the same index, in case they share memory.
    const U32 last = count - 1U;

    double afterNextSolution = 0.0;
    double nextSolution = rightSide[last] / diagonal[last];

    x[last] = nextSolution;

    for (U32 index = last; index > 0U; index--) {
        const U32 previous = index - 1U;
        const bool hasAfterNext = index < last;
        const double link = hasAfterNext ? e[previous] : 0.0;
        const double solution = (rightSide[previous] -
            superdiagonal[previous] * nextSolution -
            link * afterNextSolution) / diagonal[previous];

        x[previous] = solution;

        afterNextSolution = nextSolution;
        nextSolution = solution;
    }

    Dealloc(rightSide);
    Dealloc(superdiagonal);
    Dealloc(diagonal);
    Dealloc(subdiagonal);
}
