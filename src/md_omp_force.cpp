/*
 md_omp_force.cpp - Optimized OpenMP force kernel for Molecular Dynamics.
 Winner configuration on Deucalion ARM A64FX (0.26s, 4.27x vs WA1, PASS 14 digits):
   - Triangular upper loop (j > i, Newton's 3rd law) with OpenMP array reduction.
   - 2x i-loop unrolling (register blocking inside 32 SVE registers, halves L1D misses).
   - __restrict__ pointers on read-only positions and private reduction buffers.
   - Optional -mlow-precision-div + -DUSE_NR_REFINE (compiled only on this file)
     to replace fdiv with frecpe/frecps + 1 Newton-Raphson FMA refinement step.
 */
#include <omp.h>

extern double *rx, *ry, *rz;
extern double *ax, *ay, *az;
extern double g_Pot;

// Fast reciprocal helper: plain 1.0/x on x86_64, or 1-step Newton-Raphson via FMA
// on aarch64 with -mlow-precision-div -DUSE_NR_REFINE (full FP64 accuracy, zero fdiv).
static inline double fast_inv(double x) {
  double inv = 1.0 / x;
#ifdef USE_NR_REFINE
  inv = inv * __builtin_fma(-x, inv, 2.0);
#endif
  return inv;
}

static inline void interact_pair(double rxi, double ryi, double rzi,
                                 double rxj, double ryj, double rzj,
                                 double &axi, double &ayi, double &azi,
                                 double &axj, double &ayj, double &azj,
                                 double &pot_acc) {
  double dx = rxi - rxj;
  double dy = ryi - ryj;
  double dz = rzi - rzj;
  double rSqd = dx * dx + dy * dy + dz * dz;
  double inv_r2 = fast_inv(rSqd);
  double inv_r6 = inv_r2 * inv_r2 * inv_r2;
  pot_acc += inv_r6 * (inv_r6 - 1.0);
  double f = 24.0 * inv_r2 * inv_r6 * (2.0 * inv_r6 - 1.0);
  double fx = dx * f;
  double fy = dy * f;
  double fz = dz * f;
  axi += fx;
  ayi += fy;
  azi += fz;
  axj -= fx;
  ayj -= fy;
  azj -= fz;
}

// Triangular loop (Newton's 3rd law) + 2x i-loop unrolling + OpenMP array reduction.
// Must be called inside an active #pragma omp parallel region with ax/ay/az zeroed.
void computeAccelerations_u2(int n) {
  const double c24 = 24.0;
  const int n2 = n - (n % 2);
  const double *__restrict__ rx_p = rx;
  const double *__restrict__ ry_p = ry;
  const double *__restrict__ rz_p = rz;

#pragma omp for reduction(+ : ax[0 : n], ay[0 : n], az[0 : n], g_Pot) schedule(static, 4)
  for (int i = 0; i < n2; i += 2) {
    // Inside #pragma omp for reduction, ax/ay/az refer to thread-private reduction buffers.
    double *__restrict__ ax_p = ax;
    double *__restrict__ ay_p = ay;
    double *__restrict__ az_p = az;

    const double rx0 = rx_p[i], ry0 = ry_p[i], rz0 = rz_p[i];
    const double rx1 = rx_p[i + 1], ry1 = ry_p[i + 1], rz1 = rz_p[i + 1];

    double ax0 = 0.0, ay0 = 0.0, az0 = 0.0;
    double ax1 = 0.0, ay1 = 0.0, az1 = 0.0;
    double local_pot = 0.0;

    // Internal pair (i, i+1)
    interact_pair(rx0, ry0, rz0, rx1, ry1, rz1, ax0, ay0, az0, ax1, ay1, az1, local_pot);

    // Main SVE-512 vectorizable j loop: each particle j is loaded once and reused 2x
    for (int j = i + 2; j < n; j++) {
      const double rxj = rx_p[j];
      const double ryj = ry_p[j];
      const double rzj = rz_p[j];

      double dx0 = rx0 - rxj, dy0 = ry0 - ryj, dz0 = rz0 - rzj;
      double dx1 = rx1 - rxj, dy1 = ry1 - ryj, dz1 = rz1 - rzj;

      double inv_r2_0 = fast_inv(dx0 * dx0 + dy0 * dy0 + dz0 * dz0);
      double inv_r2_1 = fast_inv(dx1 * dx1 + dy1 * dy1 + dz1 * dz1);

      double inv_r6_0 = inv_r2_0 * inv_r2_0 * inv_r2_0;
      double inv_r6_1 = inv_r2_1 * inv_r2_1 * inv_r2_1;

      local_pot += inv_r6_0 * (inv_r6_0 - 1.0)
                 + inv_r6_1 * (inv_r6_1 - 1.0);

      double f0 = c24 * inv_r2_0 * inv_r6_0 * (2.0 * inv_r6_0 - 1.0);
      double f1 = c24 * inv_r2_1 * inv_r6_1 * (2.0 * inv_r6_1 - 1.0);

      double fx0 = dx0 * f0, fy0 = dy0 * f0, fz0 = dz0 * f0;
      double fx1 = dx1 * f1, fy1 = dy1 * f1, fz1 = dz1 * f1;

      ax0 += fx0; ay0 += fy0; az0 += fz0;
      ax1 += fx1; ay1 += fy1; az1 += fz1;

      ax_p[j] -= (fx0 + fx1);
      ay_p[j] -= (fy0 + fy1);
      az_p[j] -= (fz0 + fz1);
    }

    ax_p[i] += ax0;     ay_p[i] += ay0;     az_p[i] += az0;
    ax_p[i + 1] += ax1; ay_p[i + 1] += ay1; az_p[i + 1] += az1;
    g_Pot += local_pot;
  }
  // If N is odd (n2 == n - 1), no internal tail pair exists and all (i < n2, n-1)
  // pairs were already computed by the j < n loop above.
}
