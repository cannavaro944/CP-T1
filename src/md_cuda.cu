/*
 md_cuda.cu - CUDA Molecular Dynamics simulator (Lennard-Jones gas, NVIDIA A100).
 Phase 2 implementation featuring three progressive force-kernel versions:
   - version 1: 1D grid, 1 thread/particle, SoA coalesced global memory reads.
   - version 2: 1D grid + Shared Memory tiling of rx/ry/rz per block.
   - version 3: 2D grid (ceil(N/block), K) + Shared Memory tiling + deterministic
                fixed-order slice reduction (no double atomicAdd, saturates 108 SMs).

 CLI: ./md_cuda [N] [version] [blockSize] [K]
 Defaults (when run as ./md_cuda < inputdata.txt): N=5000, version=3, block=128, K=16.
 When K is omitted for version 3: K=16 (N<=5000), K=8 (N<=10000), K=4 (N<=20000), K=2 (N>20000).
 Compile without --use_fast_math: VelocityVerlet uses __dmul_rn/__dadd_rn (no FMA)
 to preserve 14-digit P(t) validation while force kernels use normal FP64 + FMA.
 */
#include <cuda_runtime.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CUDA_CHECK(call)                                                       \
  do {                                                                         \
    cudaError_t err__ = (call);                                                \
    if (err__ != cudaSuccess) {                                                \
      fprintf(stderr, "CUDA ERROR at %s:%d: %s\n", __FILE__, __LINE__,         \
              cudaGetErrorString(err__));                                      \
      exit(1);                                                                 \
    }                                                                          \
  } while (0)

// Number of particles and kernel configuration (optional CLI overrides)
int N = 5000;
int g_version = 3;
int g_blockSize = 128;
int g_K = 0;

// Lennard-Jones parameters in natural units
double sigma = 1.0;
double epsilon = 1.0;
double m = 1.0;
double kB = 1.0;

double NA = 6.022140857e23;
double kBSI = 1.38064852e-23; // m^2*kg/(s^2*K)

// Simulation box size and initial temperature in natural units
double L;
double Tinit;
char atype[10];

// Host SoA arrays (deterministic sequential initialization)
double *h_rx = NULL, *h_ry = NULL, *h_rz = NULL;
double *h_vx = NULL, *h_vy = NULL, *h_vz = NULL;

// Per-timestep thermodynamic stats stored on GPU during the 201-step loop
// (copied back in a single D2H transfer at the end of the simulation).
struct StepStats {
  double Temp;
  double Press;
  double KE;
  double PE;
};

// Host initialization prototypes (exact order matching WA1 src/MD.cpp)
void initialize();
void initializeVelocities();
double gaussdist();

static double wall_now_s() {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1.0e-9 * (double)ts.tv_nsec;
}

static bool is_power_of_two(int x) { return x > 0 && (x & (x - 1)) == 0; }

// ============================================================================
// CUDA Kernels
// ============================================================================

// Velocity Verlet 1st half-step: __dmul_rn/__dadd_rn prevent FMA contraction
// (exact GPU counterpart of volatile double in CPU VelocityVerlet).
__global__ void verletStep1Kernel(double *__restrict__ rx,
                                  double *__restrict__ ry,
                                  double *__restrict__ rz,
                                  double *__restrict__ vx,
                                  double *__restrict__ vy,
                                  double *__restrict__ vz,
                                  const double *__restrict__ ax,
                                  const double *__restrict__ ay,
                                  const double *__restrict__ az,
                                  int n, double dt, double half_dt,
                                  double half_dt2) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n)
    return;

  double axi = ax[i];
  double ayi = ay[i];
  double azi = az[i];

  double dx = __dmul_rn(vx[i], dt);
  double dy = __dmul_rn(vy[i], dt);
  double dz = __dmul_rn(vz[i], dt);

  double d2x = __dmul_rn(half_dt2, axi);
  double d2y = __dmul_rn(half_dt2, ayi);
  double d2z = __dmul_rn(half_dt2, azi);

  double dvx = __dmul_rn(half_dt, axi);
  double dvy = __dmul_rn(half_dt, ayi);
  double dvz = __dmul_rn(half_dt, azi);

  rx[i] = __dadd_rn(rx[i], __dadd_rn(dx, d2x));
  ry[i] = __dadd_rn(ry[i], __dadd_rn(dy, d2y));
  rz[i] = __dadd_rn(rz[i], __dadd_rn(dz, d2z));

  vx[i] = __dadd_rn(vx[i], dvx);
  vy[i] = __dadd_rn(vy[i], dvy);
  vz[i] = __dadd_rn(vz[i], dvz);
}

// Version 1: Baseline 1D grid, SoA coalesced global reads, full N x N matrix
// (no Newton's 3rd law -> zero atomic writes). Reduces PE in shared memory.
__global__ void computeForcesV1Kernel(const double *__restrict__ rx,
                                      const double *__restrict__ ry,
                                      const double *__restrict__ rz,
                                      double *__restrict__ ax,
                                      double *__restrict__ ay,
                                      double *__restrict__ az,
                                      double *__restrict__ block_pot,
                                      int n) {
  extern __shared__ double s_pot[];
  const int tid = threadIdx.x;
  const int i = blockIdx.x * blockDim.x + tid;

  double axi = 0.0, ayi = 0.0, azi = 0.0;
  double local_pot = 0.0;

  if (i < n) {
    const double rxi = rx[i];
    const double ryi = ry[i];
    const double rzi = rz[i];

    for (int j = 0; j < n; j++) {
      if (j == i)
        continue;
      double dx = rxi - rx[j];
      double dy = ryi - ry[j];
      double dz = rzi - rz[j];
      double rSqd = dx * dx + dy * dy + dz * dz;
      double inv_r2 = 1.0 / rSqd;
      double inv_r6 = inv_r2 * inv_r2 * inv_r2;
      local_pot += inv_r6 * (inv_r6 - 1.0);
      double f = 24.0 * inv_r2 * inv_r6 * (2.0 * inv_r6 - 1.0);
      axi += dx * f;
      ayi += dy * f;
      azi += dz * f;
    }

    ax[i] = axi;
    ay[i] = ayi;
    az[i] = azi;
  }

  // Divergence-free shared memory tree reduction for potential energy
  s_pot[tid] = local_pot;
  __syncthreads();
  for (int stride = blockDim.x / 2; stride >= 1; stride >>= 1) {
    if (tid < stride) {
      s_pot[tid] += s_pot[tid + stride];
    }
    __syncthreads();
  }
  if (tid == 0) {
    block_pot[blockIdx.x] = s_pot[0];
  }
}

// Version 2: 1D grid + Shared Memory tiling of rx/ry/rz per block.
// All threads execute every __syncthreads() to stay deadlock-free for tail blocks.
__global__ void computeForcesV2Kernel(const double *__restrict__ rx,
                                      const double *__restrict__ ry,
                                      const double *__restrict__ rz,
                                      double *__restrict__ ax,
                                      double *__restrict__ ay,
                                      double *__restrict__ az,
                                      double *__restrict__ block_pot,
                                      int n) {
  extern __shared__ double smem[];
  double *s_rx = smem;
  double *s_ry = smem + blockDim.x;
  double *s_rz = smem + 2 * blockDim.x;

  const int tid = threadIdx.x;
  const int i = blockIdx.x * blockDim.x + tid;
  const bool active = (i < n);

  const double rxi = active ? rx[i] : 0.0;
  const double ryi = active ? ry[i] : 0.0;
  const double rzi = active ? rz[i] : 0.0;

  double axi = 0.0, ayi = 0.0, azi = 0.0;
  double local_pot = 0.0;

  for (int tile = 0; tile < n; tile += blockDim.x) {
    int j_load = tile + tid;
    if (j_load < n) {
      s_rx[tid] = rx[j_load];
      s_ry[tid] = ry[j_load];
      s_rz[tid] = rz[j_load];
    }
    __syncthreads();

    if (active) {
      int limit = blockDim.x;
      if (tile + limit > n)
        limit = n - tile;
      for (int t = 0; t < limit; t++) {
        int j = tile + t;
        if (j == i)
          continue;
        double dx = rxi - s_rx[t];
        double dy = ryi - s_ry[t];
        double dz = rzi - s_rz[t];
        double rSqd = dx * dx + dy * dy + dz * dz;
        double inv_r2 = 1.0 / rSqd;
        double inv_r6 = inv_r2 * inv_r2 * inv_r2;
        local_pot += inv_r6 * (inv_r6 - 1.0);
        double f = 24.0 * inv_r2 * inv_r6 * (2.0 * inv_r6 - 1.0);
        axi += dx * f;
        ayi += dy * f;
        azi += dz * f;
      }
    }
    __syncthreads();
  }

  if (active) {
    ax[i] = axi;
    ay[i] = ayi;
    az[i] = azi;
  }

  // Reuse s_rx for divergence-free tree reduction of potential energy
  s_rx[tid] = local_pot;
  __syncthreads();
  for (int stride = blockDim.x / 2; stride >= 1; stride >>= 1) {
    if (tid < stride) {
      s_rx[tid] += s_rx[tid + stride];
    }
    __syncthreads();
  }
  if (tid == 0) {
    block_pot[blockIdx.x] = s_rx[0];
  }
}

// Version 3: 2D grid (ceil(N/block), K) + Shared Memory tiling.
// Splits j in [0, N) into K contiguous slices so even N=5000 saturates all 108 A100 SMs.
// Writes partial forces to ax_part[k*N + i] (reduced deterministically without atomics).
__global__ void computeForcesV3Kernel(const double *__restrict__ rx,
                                      const double *__restrict__ ry,
                                      const double *__restrict__ rz,
                                      double *__restrict__ ax_part,
                                      double *__restrict__ ay_part,
                                      double *__restrict__ az_part,
                                      double *__restrict__ block_pot,
                                      int n, int K) {
  extern __shared__ double smem[];
  double *s_rx = smem;
  double *s_ry = smem + blockDim.x;
  double *s_rz = smem + 2 * blockDim.x;

  const int tid = threadIdx.x;
  const int i = blockIdx.x * blockDim.x + tid;
  const int k = blockIdx.y;
  const bool active = (i < n);

  const int j_begin = (int)((long long)k * n / K);
  const int j_end = (int)((long long)(k + 1) * n / K);

  const double rxi = active ? rx[i] : 0.0;
  const double ryi = active ? ry[i] : 0.0;
  const double rzi = active ? rz[i] : 0.0;

  double axi = 0.0, ayi = 0.0, azi = 0.0;
  double local_pot = 0.0;

  for (int tile = j_begin; tile < j_end; tile += blockDim.x) {
    int j_load = tile + tid;
    if (j_load < j_end) {
      s_rx[tid] = rx[j_load];
      s_ry[tid] = ry[j_load];
      s_rz[tid] = rz[j_load];
    }
    __syncthreads();

    if (active) {
      int limit = blockDim.x;
      if (tile + limit > j_end)
        limit = j_end - tile;
      for (int t = 0; t < limit; t++) {
        int j = tile + t;
        if (j == i)
          continue;
        double dx = rxi - s_rx[t];
        double dy = ryi - s_ry[t];
        double dz = rzi - s_rz[t];
        double rSqd = dx * dx + dy * dy + dz * dz;
        double inv_r2 = 1.0 / rSqd;
        double inv_r6 = inv_r2 * inv_r2 * inv_r2;
        local_pot += inv_r6 * (inv_r6 - 1.0);
        double f = 24.0 * inv_r2 * inv_r6 * (2.0 * inv_r6 - 1.0);
        axi += dx * f;
        ayi += dy * f;
        azi += dz * f;
      }
    }
    __syncthreads();
  }

  if (active) {
    const size_t idx = (size_t)k * (size_t)n + (size_t)i;
    ax_part[idx] = axi;
    ay_part[idx] = ayi;
    az_part[idx] = azi;
  }

  // Reuse s_rx for divergence-free tree reduction of slice potential energy
  s_rx[tid] = local_pot;
  __syncthreads();
  for (int stride = blockDim.x / 2; stride >= 1; stride >>= 1) {
    if (tid < stride) {
      s_rx[tid] += s_rx[tid + stride];
    }
    __syncthreads();
  }
  if (tid == 0) {
    block_pot[(size_t)k * (size_t)gridDim.x + (size_t)blockIdx.x] = s_rx[0];
  }
}

// Deterministic fixed-order reduction of the K partial force slices (k = 0..K-1)
__global__ void reduceForceSlicesKernel(const double *__restrict__ ax_part,
                                        const double *__restrict__ ay_part,
                                        const double *__restrict__ az_part,
                                        double *__restrict__ ax,
                                        double *__restrict__ ay,
                                        double *__restrict__ az,
                                        int n, int K) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n)
    return;

  double sx = 0.0, sy = 0.0, sz = 0.0;
  for (int k = 0; k < K; k++) {
    size_t idx = (size_t)k * (size_t)n + (size_t)i;
    sx += ax_part[idx];
    sy += ay_part[idx];
    sz += az_part[idx];
  }
  ax[i] = sx;
  ay[i] = sy;
  az[i] = sz;
}

// Velocity Verlet 2nd half-step + elastic wall reflections + fused v^2 sum.
// Uses __dmul_rn/__dadd_rn (no FMA) to match CPU volatile double precision.
__global__ void verletStep2Kernel(const double *__restrict__ rx,
                                  const double *__restrict__ ry,
                                  const double *__restrict__ rz,
                                  double *__restrict__ vx,
                                  double *__restrict__ vy,
                                  double *__restrict__ vz,
                                  const double *__restrict__ ax,
                                  const double *__restrict__ ay,
                                  const double *__restrict__ az,
                                  double *__restrict__ block_psum,
                                  double *__restrict__ block_v2,
                                  int n, double Lbox, double half_dt,
                                  double wall_factor) {
  extern __shared__ double smem[];
  double *s_psum = smem;
  double *s_v2 = smem + blockDim.x;

  const int tid = threadIdx.x;
  const int i = blockIdx.x * blockDim.x + tid;

  double my_psum = 0.0;
  double my_v2 = 0.0;

  if (i < n) {
    double dvx = __dmul_rn(half_dt, ax[i]);
    double dvy = __dmul_rn(half_dt, ay[i]);
    double dvz = __dmul_rn(half_dt, az[i]);

    double vxi = __dadd_rn(vx[i], dvx);
    double vyi = __dadd_rn(vy[i], dvy);
    double vzi = __dadd_rn(vz[i], dvz);

    double rxi = rx[i];
    double ryi = ry[i];
    double rzi = rz[i];

    if (rxi < 0.0 || rxi >= Lbox) {
      vxi = -vxi;
      double dp = __dmul_rn(wall_factor, fabs(vxi));
      my_psum = __dadd_rn(my_psum, dp);
    }
    if (ryi < 0.0 || ryi >= Lbox) {
      vyi = -vyi;
      double dp = __dmul_rn(wall_factor, fabs(vyi));
      my_psum = __dadd_rn(my_psum, dp);
    }
    if (rzi < 0.0 || rzi >= Lbox) {
      vzi = -vzi;
      double dp = __dmul_rn(wall_factor, fabs(vzi));
      my_psum = __dadd_rn(my_psum, dp);
    }

    vx[i] = vxi;
    vy[i] = vyi;
    vz[i] = vzi;

    my_v2 = vxi * vxi + vyi * vyi + vzi * vzi;
  }

  s_psum[tid] = my_psum;
  s_v2[tid] = my_v2;
  __syncthreads();

  for (int stride = blockDim.x / 2; stride >= 1; stride >>= 1) {
    if (tid < stride) {
      s_psum[tid] += s_psum[tid + stride];
      s_v2[tid] += s_v2[tid + stride];
    }
    __syncthreads();
  }

  if (tid == 0) {
    block_psum[blockIdx.x] = s_psum[0];
    block_v2[blockIdx.x] = s_v2[0];
  }
}

// Deterministic single-block final reduction of per-block scalars into stats[step].
__global__ void finalizeStepStatsKernel(const double *__restrict__ block_pot,
                                        int n_pot_blocks,
                                        const double *__restrict__ block_psum,
                                        const double *__restrict__ block_v2,
                                        int n_vel_blocks,
                                        StepStats *__restrict__ stats,
                                        int step, double inv_area,
                                        double PressFac, double inv_N,
                                        double half_m, double eps,
                                        double temp_scale) {
  __shared__ double s_pot[256];
  __shared__ double s_psum[256];
  __shared__ double s_v2[256];

  const int tid = threadIdx.x;

  double pot_acc = 0.0;
  for (int idx = tid; idx < n_pot_blocks; idx += blockDim.x) {
    pot_acc += block_pot[idx];
  }
  double psum_acc = 0.0;
  double v2_acc = 0.0;
  for (int idx = tid; idx < n_vel_blocks; idx += blockDim.x) {
    psum_acc += block_psum[idx];
    v2_acc += block_v2[idx];
  }

  s_pot[tid] = pot_acc;
  s_psum[tid] = psum_acc;
  s_v2[tid] = v2_acc;
  __syncthreads();

  for (int stride = blockDim.x / 2; stride >= 1; stride >>= 1) {
    if (tid < stride) {
      s_pot[tid] += s_pot[tid + stride];
      s_psum[tid] += s_psum[tid + stride];
      s_v2[tid] += s_v2[tid + stride];
    }
    __syncthreads();
  }

  if (tid == 0) {
    double press = (s_psum[0] * inv_area) * PressFac;
    double mvs = s_v2[0] * inv_N;
    double ke = half_m * s_v2[0];
    // All ordered pairs (i, j) with i != j are summed -> factor 4.0 * epsilon
    double pe = 4.0 * eps * s_pot[0];
    double temp = mvs * temp_scale;

    stats[step].Temp = temp;
    stats[step].Press = press;
    stats[step].KE = ke;
    stats[step].PE = pe;
  }
}

static void launchForces(int version, int grid1D, int blockSize, int K, int n,
                         const double *d_rx, const double *d_ry,
                         const double *d_rz, double *d_ax, double *d_ay,
                         double *d_az, double *d_ax_part, double *d_ay_part,
                         double *d_az_part, double *d_block_pot) {
  if (version == 1) {
    size_t shmem = (size_t)blockSize * sizeof(double);
    computeForcesV1Kernel<<<grid1D, blockSize, shmem>>>(
        d_rx, d_ry, d_rz, d_ax, d_ay, d_az, d_block_pot, n);
  } else if (version == 2 || K == 1) {
    size_t shmem = (size_t)3 * (size_t)blockSize * sizeof(double);
    computeForcesV2Kernel<<<grid1D, blockSize, shmem>>>(
        d_rx, d_ry, d_rz, d_ax, d_ay, d_az, d_block_pot, n);
  } else {
    size_t shmem = (size_t)3 * (size_t)blockSize * sizeof(double);
    dim3 grid2D((unsigned int)grid1D, (unsigned int)K);
    computeForcesV3Kernel<<<grid2D, blockSize, shmem>>>(
        d_rx, d_ry, d_rz, d_ax_part, d_ay_part, d_az_part, d_block_pot, n, K);
    reduceForceSlicesKernel<<<grid1D, blockSize>>>(
        d_ax_part, d_ay_part, d_az_part, d_ax, d_ay, d_az, n, K);
  }
}

// ============================================================================
// Main
// ============================================================================

int main(int argc, char *argv[]) {
  const double t_wall_start = wall_now_s();

  // Optional CLI: ./md_cuda [N] [version] [blockSize] [K]
  if (argc >= 2) {
    N = atoi(argv[1]);
    if (N < 2) {
      fprintf(stderr, "ERROR: N must be >= 2 (got '%s')\n", argv[1]);
      return 1;
    }
  }
  if (argc >= 3) {
    g_version = atoi(argv[2]);
    if (g_version < 1 || g_version > 3) {
      fprintf(stderr, "ERROR: version must be 1, 2, or 3 (got '%s')\n", argv[2]);
      return 1;
    }
  }
  if (argc >= 4) {
    g_blockSize = atoi(argv[3]);
    if (g_blockSize < 32 || g_blockSize > 1024 || !is_power_of_two(g_blockSize)) {
      fprintf(stderr, "ERROR: blockSize must be a power of 2 in [32, 1024] (got '%s')\n",
              argv[3]);
      return 1;
    }
  }
  if (argc >= 5) {
    g_K = atoi(argv[4]);
    if (g_K < 1) {
      fprintf(stderr, "ERROR: K must be >= 1 (got '%s')\n", argv[4]);
      return 1;
    }
    if (g_version != 3) {
      g_K = 1;
    }
  } else {
    if (g_version != 3) {
      g_K = 1;
    } else if (N <= 5000) {
      g_K = 16;
    } else if (N <= 10000) {
      g_K = 8;
    } else if (N <= 20000) {
      g_K = 4;
    } else {
      g_K = 2;
    }
  }

  double dt, Vol, rho;
  double VolFac, TempFac, PressFac, timefac;
  char prefix[1000], tfn[1000], ofn[1000], afn[1000];
  FILE *tfp, *ofp, *afp;

  printf("\n  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("                  WELCOME TO WILLY P CHEM MD!\n");
  printf("  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("\n  ENTER A TITLE FOR YOUR CALCULATION!\n");
  if (scanf("%999s", prefix) != 1) {
    fprintf(stderr, "ERROR: failed to read prefix\n");
    return 1;
  }
  strcpy(tfn, prefix);
  strcat(tfn, "_traj.xyz");
  strcpy(ofn, prefix);
  strcat(ofn, "_output.txt");
  strcpy(afn, prefix);
  strcat(afn, "_average.txt");

  printf("\n  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("                  TITLE ENTERED AS '%s'\n", prefix);
  printf("  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");

  printf("\n  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("  WHICH NOBLE GAS WOULD YOU LIKE TO SIMULATE? (DEFAULT IS ARGON)\n");
  printf("\n  FOR HELIUM,  TYPE 'He' THEN PRESS 'return' TO CONTINUE\n");
  printf("  FOR NEON,    TYPE 'Ne' THEN PRESS 'return' TO CONTINUE\n");
  printf("  FOR ARGON,   TYPE 'Ar' THEN PRESS 'return' TO CONTINUE\n");
  printf("  FOR KRYPTON, TYPE 'Kr' THEN PRESS 'return' TO CONTINUE\n");
  printf("  FOR XENON,   TYPE 'Xe' THEN PRESS 'return' TO CONTINUE\n");
  printf("  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  if (scanf("%9s", atype) != 1) {
    fprintf(stderr, "ERROR: failed to read atom type\n");
    return 1;
  }

  if (strcmp(atype, "He") == 0) {
    VolFac = 1.8399744000000005e-29;
    PressFac = 8152287.336171632;
    TempFac = 10.864459551225972;
    timefac = 1.7572698825166272e-12;
  } else if (strcmp(atype, "Ne") == 0) {
    VolFac = 2.0570823999999997e-29;
    PressFac = 27223022.27659913;
    TempFac = 40.560648991243625;
    timefac = 2.1192341945685407e-12;
  } else if (strcmp(atype, "Ar") == 0) {
    VolFac = 3.7949992920124995e-29;
    PressFac = 51695201.06691862;
    TempFac = 142.0950000000000;
    timefac = 2.09618e-12;
  } else if (strcmp(atype, "Kr") == 0) {
    VolFac = 4.5882712000000004e-29;
    PressFac = 59935428.40275003;
    TempFac = 199.1817584391428;
    timefac = 8.051563913585078e-13;
  } else if (strcmp(atype, "Xe") == 0) {
    VolFac = 5.4872e-29;
    PressFac = 70527773.72794868;
    TempFac = 280.30305642163006;
    timefac = 9.018957925790732e-13;
  } else {
    VolFac = 3.7949992920124995e-29;
    PressFac = 51695201.06691862;
    TempFac = 142.0950000000000;
    timefac = 2.09618e-12;
    strcpy(atype, "Ar");
  }

  printf("\n  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("\n                     YOU ARE SIMULATING %s GAS! \n", atype);
  printf("\n  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("\n  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("\n  YOU WILL NOW ENTER A FEW SIMULATION PARAMETERS\n");
  printf("  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n");
  printf("\n\n  ENTER THE INTIAL TEMPERATURE OF YOUR GAS IN KELVIN\n");
  if (scanf("%lf", &Tinit) != 1) {
    fprintf(stderr, "ERROR: failed to read Tinit\n");
    return 1;
  }
  if (Tinit < 0.0) {
    printf("\n  !!!!! ABSOLUTE TEMPERATURE MUST BE A POSITIVE NUMBER!  PLEASE "
           "TRY AGAIN WITH A POSITIVE TEMPERATURE!!!\n");
    exit(0);
  }
  Tinit /= TempFac;

  printf("\n\n  ENTER THE NUMBER DENSITY IN moles/m^3\n");
  printf("  FOR REFERENCE, NUMBER DENSITY OF AN IDEAL GAS AT STP IS ABOUT 40 "
         "moles/m^3\n");
  printf("  NUMBER DENSITY OF LIQUID ARGON AT 1 ATM AND 87 K IS ABOUT 35000 "
         "moles/m^3\n");
  if (scanf("%lf", &rho) != 1) {
    fprintf(stderr, "ERROR: failed to read rho\n");
    return 1;
  }

  Vol = N / (rho * NA);
  Vol /= VolFac;
  if (Vol < N) {
    printf("\n\n\n  YOUR DENSITY IS VERY HIGH!\n\n");
    printf("  THE NUMBER OF PARTICLES IS %i AND THE AVAILABLE VOLUME IS %f "
           "NATURAL UNITS\n",
           N, Vol);
    printf("  SIMULATIONS WITH DENSITY GREATER THAN 1 PARTCICLE/(1 Natural "
           "Unit of Volume) MAY DIVERGE\n");
    printf("  PLEASE ADJUST YOUR INPUT FILE ACCORDINGLY AND RETRY\n\n");
    exit(0);
  }
  L = pow(Vol, (1.0 / 3.0));

  tfp = fopen(tfn, "w");
  ofp = fopen(ofn, "w");
  afp = fopen(afn, "w");
  if (!tfp || !ofp || !afp) {
    perror("Erro ao abrir ficheiros de output");
    exit(1);
  }

  int NumTime;
  if (strcmp(atype, "He") == 0) {
    dt = 0.2e-14 / timefac;
    NumTime = 50000;
  } else {
    dt = 0.5e-14 / timefac;
    NumTime = 200;
  }
  const int nSteps = NumTime + 1;

  // Allocate and deterministically initialize host arrays
  const size_t nBytes = (size_t)N * sizeof(double);
  h_rx = (double *)malloc(nBytes);
  h_ry = (double *)malloc(nBytes);
  h_rz = (double *)malloc(nBytes);
  h_vx = (double *)malloc(nBytes);
  h_vy = (double *)malloc(nBytes);
  h_vz = (double *)malloc(nBytes);
  StepStats *h_stats = (StepStats *)malloc((size_t)nSteps * sizeof(StepStats));
  if (!h_rx || !h_ry || !h_rz || !h_vx || !h_vy || !h_vz || !h_stats) {
    fprintf(stderr, "ERROR: host malloc failed\n");
    exit(1);
  }

  initialize();
  fprintf(tfp, "%i\n", N);

  const double VolSI = Vol * VolFac;
  const double dt_SI = dt * timefac;
  const double temp_scale = (m / (3.0 * kB)) * TempFac;
  const double gc_scale = (NA * VolSI) / N;
  const double Z_scale = VolSI / (N * kBSI);
  const double half_dt = 0.5 * dt;
  const double half_dt2 = 0.5 * dt * dt;
  const double wall_factor = 2.0 * m / dt;
  const double inv_area = 1.0 / (6.0 * L * L);
  const double inv_N = 1.0 / N;
  const double half_m = 0.5 * m;

  const int grid1D = (N + g_blockSize - 1) / g_blockSize;
  const int effectiveK = (g_version == 3) ? g_K : 1;
  const int nPotBlocks = grid1D * effectiveK;

  // Allocate GPU device memory (all arrays stay resident across all 201 steps)
  double *d_rx = NULL, *d_ry = NULL, *d_rz = NULL;
  double *d_vx = NULL, *d_vy = NULL, *d_vz = NULL;
  double *d_ax = NULL, *d_ay = NULL, *d_az = NULL;
  double *d_ax_part = NULL, *d_ay_part = NULL, *d_az_part = NULL;
  double *d_block_pot = NULL, *d_block_psum = NULL, *d_block_v2 = NULL;
  StepStats *d_stats = NULL;

  CUDA_CHECK(cudaMalloc(&d_rx, nBytes));
  CUDA_CHECK(cudaMalloc(&d_ry, nBytes));
  CUDA_CHECK(cudaMalloc(&d_rz, nBytes));
  CUDA_CHECK(cudaMalloc(&d_vx, nBytes));
  CUDA_CHECK(cudaMalloc(&d_vy, nBytes));
  CUDA_CHECK(cudaMalloc(&d_vz, nBytes));
  CUDA_CHECK(cudaMalloc(&d_ax, nBytes));
  CUDA_CHECK(cudaMalloc(&d_ay, nBytes));
  CUDA_CHECK(cudaMalloc(&d_az, nBytes));

  if (g_version == 3 && effectiveK > 1) {
    size_t partBytes = (size_t)effectiveK * nBytes;
    CUDA_CHECK(cudaMalloc(&d_ax_part, partBytes));
    CUDA_CHECK(cudaMalloc(&d_ay_part, partBytes));
    CUDA_CHECK(cudaMalloc(&d_az_part, partBytes));
  }

  CUDA_CHECK(cudaMalloc(&d_block_pot, (size_t)nPotBlocks * sizeof(double)));
  CUDA_CHECK(cudaMalloc(&d_block_psum, (size_t)grid1D * sizeof(double)));
  CUDA_CHECK(cudaMalloc(&d_block_v2, (size_t)grid1D * sizeof(double)));
  CUDA_CHECK(cudaMalloc(&d_stats, (size_t)nSteps * sizeof(StepStats)));

  // Single H2D transfer before the simulation loop
  CUDA_CHECK(cudaMemcpy(d_rx, h_rx, nBytes, cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_ry, h_ry, nBytes, cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_rz, h_rz, nBytes, cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_vx, h_vx, nBytes, cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_vy, h_vy, nBytes, cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemcpy(d_vz, h_vz, nBytes, cudaMemcpyHostToDevice));

  cudaEvent_t ev_start, ev_stop;
  CUDA_CHECK(cudaEventCreate(&ev_start));
  CUDA_CHECK(cudaEventCreate(&ev_stop));

  const size_t shmem_v2 = (size_t)2 * (size_t)g_blockSize * sizeof(double);

  // Measure pure GPU simulation time (initial forces + all NumTime + 1 steps)
  CUDA_CHECK(cudaEventRecord(ev_start));

  launchForces(g_version, grid1D, g_blockSize, effectiveK, N, d_rx, d_ry, d_rz,
               d_ax, d_ay, d_az, d_ax_part, d_ay_part, d_az_part, d_block_pot);

  for (int step = 0; step < nSteps; step++) {
    verletStep1Kernel<<<grid1D, g_blockSize>>>(d_rx, d_ry, d_rz, d_vx, d_vy,
                                               d_vz, d_ax, d_ay, d_az, N, dt,
                                               half_dt, half_dt2);

    launchForces(g_version, grid1D, g_blockSize, effectiveK, N, d_rx, d_ry,
                 d_rz, d_ax, d_ay, d_az, d_ax_part, d_ay_part, d_az_part,
                 d_block_pot);

    verletStep2Kernel<<<grid1D, g_blockSize, shmem_v2>>>(
        d_rx, d_ry, d_rz, d_vx, d_vy, d_vz, d_ax, d_ay, d_az, d_block_psum,
        d_block_v2, N, L, half_dt, wall_factor);

    finalizeStepStatsKernel<<<1, 256>>>(d_block_pot, nPotBlocks, d_block_psum,
                                        d_block_v2, grid1D, d_stats, step,
                                        inv_area, PressFac, inv_N, half_m,
                                        epsilon, temp_scale);
  }

  CUDA_CHECK(cudaEventRecord(ev_stop));
  CUDA_CHECK(cudaEventSynchronize(ev_stop));
  CUDA_CHECK(cudaGetLastError());

  float gpu_sim_ms = 0.0f;
  CUDA_CHECK(cudaEventElapsedTime(&gpu_sim_ms, ev_start, ev_stop));

  // Single D2H transfer at the end of the simulation
  CUDA_CHECK(cudaMemcpy(h_stats, d_stats, (size_t)nSteps * sizeof(StepStats),
                        cudaMemcpyDeviceToHost));

  // Write output files from host buffer
  const int tenp = (int)floor(NumTime / 10.0);
  double Tavg = 0.0, Pavg = 0.0;

  fprintf(ofp,
          "  time (s)              T(t) (K)              P(t) (Pa)           "
          "Kinetic En. (n.u.)     Potential En. (n.u.) Total En. (n.u.)\n");
  printf("  PERCENTAGE OF CALCULATION COMPLETE:\n  [");
  for (int step = 0; step < nSteps; step++) {
    if (tenp > 0) {
      if (step == tenp)
        printf(" 10 |");
      else if (step == 2 * tenp)
        printf(" 20 |");
      else if (step == 3 * tenp)
        printf(" 30 |");
      else if (step == 4 * tenp)
        printf(" 40 |");
      else if (step == 5 * tenp)
        printf(" 50 |");
      else if (step == 6 * tenp)
        printf(" 60 |");
      else if (step == 7 * tenp)
        printf(" 70 |");
      else if (step == 8 * tenp)
        printf(" 80 |");
      else if (step == 9 * tenp)
        printf(" 90 |");
      else if (step == 10 * tenp)
        printf(" 100 ]\n");
    }

    double Temp = h_stats[step].Temp;
    double Press = h_stats[step].Press;
    double KE = h_stats[step].KE;
    double PE = h_stats[step].PE;
    Tavg += Temp;
    Pavg += Press;

    fprintf(ofp, "  %8.4e  %20.8f  %20.8f %20.8f  %20.8f  %20.8f \n",
            step * dt_SI, Temp, Press, KE, PE, KE + PE);
  }
  fflush(stdout);

  Pavg /= NumTime;
  Tavg /= NumTime;
  double Z = (Pavg * Z_scale) / Tavg;
  double gc = (Pavg * gc_scale) / Tavg;

  fprintf(afp, "  Total Time (s)      T (K)               P (Pa)      PV/nT "
               "(J/(mol K))         Z           V (m^3)              N\n");
  fprintf(afp,
          " --------------   -----------        ---------------   "
          "--------------   ---------------   ------------   -----------\n");
  fprintf(afp,
          "  %8.4e  %15.5f       %15.5f     %10.5f       %10.5f        %10.5e  "
          "       %i\n",
          nSteps * dt_SI, Tavg, Pavg, gc, Z, VolSI, N);

  printf("\n  TO ANIMATE YOUR SIMULATION, OPEN THE FILE \n  '%s' WITH VMD "
         "AFTER THE SIMULATION COMPLETES\n",
         tfn);
  printf("\n  TO ANALYZE INSTANTANEOUS DATA ABOUT YOUR MOLECULE, OPEN THE FILE \n "
         " '%s' WITH YOUR FAVORITE TEXT EDITOR OR IMPORT THE DATA INTO EXCEL\n",
         ofn);
  printf("\n  THE FOLLOWING THERMODYNAMIC AVERAGES WILL BE COMPUTED AND "
         "WRITTEN TO THE FILE  \n  '%s':\n",
         afn);
  printf("\n  AVERAGE TEMPERATURE (K):                 %15.5f\n", Tavg);
  printf("\n  AVERAGE PRESSURE  (Pa):                  %15.5f\n", Pavg);
  printf("\n  PV/nT (J * mol^-1 K^-1):                 %15.5f\n", gc);
  printf("\n  PERCENT ERROR of pV/nT AND GAS CONSTANT: %15.5f\n",
         100.0 * fabs(gc - 8.3144598) / 8.3144598);
  printf("\n  THE COMPRESSIBILITY (unitless):          %15.5f \n", Z);
  printf("\n  TOTAL VOLUME (m^3):                      %10.5e \n", VolSI);
  printf("\n  NUMBER OF PARTICLES (unitless):          %i \n", N);

  fclose(tfp);
  fclose(ofp);
  fclose(afp);

  CUDA_CHECK(cudaEventDestroy(ev_start));
  CUDA_CHECK(cudaEventDestroy(ev_stop));
  CUDA_CHECK(cudaFree(d_rx));
  CUDA_CHECK(cudaFree(d_ry));
  CUDA_CHECK(cudaFree(d_rz));
  CUDA_CHECK(cudaFree(d_vx));
  CUDA_CHECK(cudaFree(d_vy));
  CUDA_CHECK(cudaFree(d_vz));
  CUDA_CHECK(cudaFree(d_ax));
  CUDA_CHECK(cudaFree(d_ay));
  CUDA_CHECK(cudaFree(d_az));
  if (d_ax_part) {
    CUDA_CHECK(cudaFree(d_ax_part));
    CUDA_CHECK(cudaFree(d_ay_part));
    CUDA_CHECK(cudaFree(d_az_part));
  }
  CUDA_CHECK(cudaFree(d_block_pot));
  CUDA_CHECK(cudaFree(d_block_psum));
  CUDA_CHECK(cudaFree(d_block_v2));
  CUDA_CHECK(cudaFree(d_stats));

  free(h_rx);
  free(h_ry);
  free(h_rz);
  free(h_vx);
  free(h_vy);
  free(h_vz);
  free(h_stats);

  const double wall_total_s = wall_now_s() - t_wall_start;
  fprintf(stderr,
          "MD_CUDA_TIMING ver=%d N=%d block=%d K=%d gpu_sim_ms=%.3f "
          "wall_total_s=%.6f\n",
          g_version, N, g_blockSize, effectiveK, gpu_sim_ms, wall_total_s);

  return 0;
}

// ============================================================================
// Deterministic Host Initialization (exact order matching src/MD.cpp)
// ============================================================================

void initialize() {
  int n = (int)ceil(pow(N, 1.0 / 3.0));
  double pos = L / n;

  int p = 0;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      for (int k = 0; k < n; k++) {
        if (p < N) {
          h_rx[p] = (i + 0.5) * pos;
          h_ry[p] = (j + 0.5) * pos;
          h_rz[p] = (k + 0.5) * pos;
        }
        p++;
      }
    }
  }

  initializeVelocities();
}

void initializeVelocities() {
  for (int i = 0; i < N; i++) {
    h_vx[i] = gaussdist();
    h_vy[i] = gaussdist();
    h_vz[i] = gaussdist();
  }

  double vCMx = 0.0, vCMy = 0.0, vCMz = 0.0;
  for (int i = 0; i < N; i++) {
    vCMx += m * h_vx[i];
    vCMy += m * h_vy[i];
    vCMz += m * h_vz[i];
  }

  const double inv_Nm = 1.0 / (N * m);
  vCMx *= inv_Nm;
  vCMy *= inv_Nm;
  vCMz *= inv_Nm;

  double vSqdSum = 0.0;
  for (int i = 0; i < N; i++) {
    double vxi = h_vx[i] - vCMx;
    double vyi = h_vy[i] - vCMy;
    double vzi = h_vz[i] - vCMz;

    h_vx[i] = vxi;
    h_vy[i] = vyi;
    h_vz[i] = vzi;

    vSqdSum += vxi * vxi + vyi * vyi + vzi * vzi;
  }

  const double lambda = sqrt(3.0 * (N - 1) * Tinit / vSqdSum);
  for (int i = 0; i < N; i++) {
    h_vx[i] *= lambda;
    h_vy[i] *= lambda;
    h_vz[i] *= lambda;
  }
}

double gaussdist() {
  static bool available = false;
  static double gset;
  double fac, rsq, v1, v2;
  if (!available) {
    do {
      v1 = 2.0 * rand() / (double)RAND_MAX - 1.0;
      v2 = 2.0 * rand() / (double)RAND_MAX - 1.0;
      rsq = v1 * v1 + v2 * v2;
    } while (rsq >= 1.0 || rsq == 0.0);

    fac = sqrt(-2.0 * log(rsq) / rsq);
    gset = v1 * fac;
    available = true;

    return v2 * fac;
  } else {
    available = false;
    return gset;
  }
}
