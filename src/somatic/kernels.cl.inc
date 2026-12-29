R"CL(
// Steps on the GPU. Built with these set: UNITS, ROWS, COLS, DIMS, TRAINING_ROWS,
// GROUP (units per work-group), GROUPS (work-groups per trial), METRIC, BATCH.
#pragma OPENCL FP_CONTRACT OFF
#ifdef DOUBLE
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
typedef double real;
#define ONE 1.0
#else
typedef float real;
#define ONE 1.0f
#endif

#define EUCLID 0
#define COSINE 1
#define PEARSON 2

// The maps of all trials, one after the other. Within a map the units sit side
// by side for each sample, so neighbouring work-items read neighbouring values.
#define CELL(map, trial, d, unit) map[((size_t)(trial) * DIMS + (d)) * UNITS + (unit)]

real similarityToDistance(real together, real a, real b) {
    return ONE - ((a == 0 || b == 0) ? -ONE : together / (a * b));
}

// Moves one unit towards the row shown last, then compares it with the next
// row. The best unit of each work-group goes to `groupUnit`.
__kernel void trainStep(__global real* map, __global const real* data, __global const int* order,
                   __global const int* winner, __global const ushort* times, __global const ushort* hexDistance,
                   __global const real* falloff, __global real* groupDistance, __global int* groupUnit,
                   __local real* distances, const real rate, const int lastPosition, const int nextPosition,
                   const int update) {
    const int unit = get_global_id(0), trial = get_global_id(1);
    real distance = INFINITY;
    if (unit < UNITS) {
        int passes = 0;
        real weight = 0;
        if (update) {
            const int row = unit / COLS, col = unit % COLS;
            const int best = winner[trial];
            const int bestRow = best / COLS, bestCol = best % COLS, parity = bestRow & 1;
            if (unit == best) {
                passes = 1;
                weight = rate;
            } else {
                const int rowStep = (row - bestRow + ROWS) % ROWS, colStep = (col - bestCol + COLS) % COLS;
                passes = times[(parity * ROWS + rowStep) * COLS + colStep];
                const int away = hexDistance[(parity * (2 * ROWS - 1) + row - bestRow + ROWS - 1) * (2 * COLS - 1) +
                                             col - bestCol + COLS - 1];
                weight = (real)(float)(rate * falloff[away]);
            }
        }
        __global const int* shown = order + (size_t)trial * TRAINING_ROWS;
        __global const real* last = data + (size_t)shown[lastPosition] * DIMS;
        __global const real* next = data + (size_t)shown[nextPosition] * DIMS;

        real sum = 0, unitSum = 0, nextSum = 0;
        for (int d = 0; d < DIMS; ++d) {
            real value = CELL(map, trial, d, unit);
            if (passes) {
                const real target = last[d];
                for (int p = 0; p < passes; ++p) value += weight * (target - value);
                CELL(map, trial, d, unit) = value;
            }
#if METRIC == EUCLID
            const real gap = next[d] - value;
            sum += gap * gap;
#elif METRIC == COSINE
            sum += next[d] * value;
            unitSum += value * value;
            nextSum += next[d] * next[d];
#else
            unitSum += value;
            nextSum += next[d];
#endif
        }
#if METRIC == EUCLID
        distance = sum;
#elif METRIC == COSINE
        distance = similarityToDistance(sum, sqrt(nextSum), sqrt(unitSum));
#else
        const real unitMean = unitSum / DIMS, nextMean = nextSum / DIMS;
        real unitSpread = 0, nextSpread = 0;
        for (int d = 0; d < DIMS; ++d) {
            const real a = next[d] - nextMean, b = CELL(map, trial, d, unit) - unitMean;
            nextSpread += a * a;
            unitSpread += b * b;
            sum += a * b;
        }
        distance = similarityToDistance(sum / DIMS, sqrt(nextSpread / DIMS), sqrt(unitSpread / DIMS));
#endif
    }

    const int lane = get_local_id(0);
    distances[lane] = distance;
    barrier(CLK_LOCAL_MEM_FENCE);
    if (lane == 0) {
        int best = 0;
        for (int i = 1; i < GROUP; ++i)
            if (distances[i] < distances[best]) best = i;
        const int slot = trial * GROUPS + get_group_id(0);
        groupDistance[slot] = distances[best];
        groupUnit[slot] = unit + best;
    }
}

// The best unit of each trial. Ties go to the lowest unit, as on the CPU.
__kernel void pickWinner(__global const real* groupDistance, __global const int* groupUnit, __global int* winner) {
    const int trial = get_global_id(0);
    int best = trial * GROUPS;
    for (int i = trial * GROUPS + 1; i < (trial + 1) * GROUPS; ++i)
        if (groupDistance[i] < groupDistance[best]) best = i;
    winner[trial] = groupUnit[best];
}

// The distance from each row of a batch to its nearest unit in each trial.
// `rows` holds the batch with the rows side by side for each sample.
__kernel void score(__global const real* map, __global const real* rows, __global real* nearest) {
    const int row = get_global_id(0), trial = get_global_id(1);
    real best = INFINITY;
    real rowSum = 0, rowSpread = 0;
#if METRIC != EUCLID
    for (int d = 0; d < DIMS; ++d) {
        const real value = rows[(size_t)d * BATCH + row];
#if METRIC == COSINE
        rowSum += value * value;
#else
        rowSum += value;
#endif
    }
#if METRIC == COSINE
    rowSum = sqrt(rowSum);
#else
    rowSum /= DIMS;
    for (int d = 0; d < DIMS; ++d) {
        const real a = rows[(size_t)d * BATCH + row] - rowSum;
        rowSpread += a * a;
    }
    rowSpread = sqrt(rowSpread / DIMS);
#endif
#endif
    for (int unit = 0; unit < UNITS; ++unit) {
        real sum = 0, unitSum = 0;
        for (int d = 0; d < DIMS; ++d) {
            const real value = CELL(map, trial, d, unit);
#if METRIC == EUCLID
            const real gap = rows[(size_t)d * BATCH + row] - value;
            sum += gap * gap;
#elif METRIC == COSINE
            sum += rows[(size_t)d * BATCH + row] * value;
            unitSum += value * value;
#else
            unitSum += value;
#endif
        }
#if METRIC == COSINE
        sum = similarityToDistance(sum, rowSum, sqrt(unitSum));
#elif METRIC == PEARSON
        const real unitMean = unitSum / DIMS;
        real unitSpread = 0;
        for (int d = 0; d < DIMS; ++d) {
            const real a = rows[(size_t)d * BATCH + row] - rowSum, b = CELL(map, trial, d, unit) - unitMean;
            unitSpread += b * b;
            sum += a * b;
        }
        sum = similarityToDistance(sum / DIMS, rowSpread, sqrt(unitSpread / DIMS));
#endif
        if (sum < best) best = sum;
    }
    nearest[(size_t)trial * BATCH + row] = best;
}
)CL"
