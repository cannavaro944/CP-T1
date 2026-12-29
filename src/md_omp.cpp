/*
 md_omp.cpp - Optimized OpenMP Molecular Dynamics simulator (Lennard-Jones gas).
 Compiled with exact FP64 divisions (no -mlow-precision-div). The force kernel
 lives in src/md_omp_force.cpp so A64FX reciprocal-refinement flags apply only there.

 Key improvements over WA1 (src/MD.cpp):
   - Optional CLI particle count N (default: 5000).
   - 64-byte aligned dynamic SoA arrays with parallel first-touch.
   - Single OpenMP parallel region reused across all timesteps.
   - Fused MeanSquaredVelocity + Kinetic inside VelocityVerlet 2nd half-step.
   - volatile double intermediates in VelocityVerlet to block FMA contraction
     and preserve 14-digit P(t) validation under -ffast-math.
 */
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// Force kernel defined in src/md_omp_force.cpp
extern void computeAccelerations_u2(int n);

// Number of particles (default 5000; optionally overridden by argv[1])
int N = 5000;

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

// Dynamic 64-byte aligned SoA arrays
double *rx = NULL, *ry = NULL, *rz = NULL;
double *vx = NULL, *vy = NULL, *vz = NULL;
double *ax = NULL, *ay = NULL, *az = NULL;

// Shared reduction accumulators inside the single OpenMP parallel region
double g_Pot = 0.0;
double g_psum = 0.0;
double g_v2_sum = 0.0;

// Atom type
char atype[10];

// Function prototypes
void allocateArrays(int n);
void freeArrays();
void initialize();
void initializeVelocities();
double gaussdist();

static double *alloc_aligned_64(int n) {
  void *ptr = NULL;
  size_t bytes = (size_t)n * sizeof(double);
  if (posix_memalign(&ptr, 64, bytes) != 0 || ptr == NULL) {
    fprintf(stderr, "ERROR: posix_memalign failed for %zu bytes\n", bytes);
    exit(1);
  }
  return (double *)ptr;
}

void allocateArrays(int n) {
  rx = alloc_aligned_64(n);
  ry = alloc_aligned_64(n);
  rz = alloc_aligned_64(n);
  vx = alloc_aligned_64(n);
  vy = alloc_aligned_64(n);
  vz = alloc_aligned_64(n);
  ax = alloc_aligned_64(n);
  ay = alloc_aligned_64(n);
  az = alloc_aligned_64(n);
}

void freeArrays() {
  free(rx);
  free(ry);
  free(rz);
  free(vx);
  free(vy);
  free(vz);
  free(ax);
  free(ay);
  free(az);
}

int main(int argc, char *argv[]) {
  double dt, Vol, Temp, Press, Pavg, Tavg, rho;
  double VolFac, TempFac, PressFac, timefac;
  double KE, PE, mvs, gc, Z;
  char prefix[1000], tfn[1000], ofn[1000], afn[1000];
  FILE *tfp, *ofp, *afp;

  // Optional CLI argument for N (default 5000)
  if (argc >= 2) {
    int n_arg = atoi(argv[1]);
    if (n_arg < 2) {
      fprintf(stderr, "ERROR: N must be >= 2 (got '%s')\n", argv[1]);
      return 1;
    }
    N = n_arg;
  }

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

  allocateArrays(N);
  // Deterministic sequential initialization (exact order x, y, z)
  initialize();

  fprintf(tfp, "%i\n", N);

  Pavg = 0.0;
  Tavg = 0.0;

  const int tenp = (int)floor(NumTime / 10.0);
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

  fprintf(ofp,
          "  time (s)              T(t) (K)              P(t) (Pa)           "
          "Kinetic En. (n.u.)     Potential En. (n.u.) Total En. (n.u.)\n");
  printf("  PERCENTAGE OF CALCULATION COMPLETE:\n  [");
  fflush(stdout);

  const double t_sim_start = omp_get_wtime();

  // Single OpenMP parallel region reused across all timesteps (avoids repeated fork-join)
#pragma omp parallel
  {
    // First-touch initialization of acceleration arrays
#pragma omp for schedule(static)
    for (int i = 0; i < N; i++) {
      ax[i] = 0.0;
      ay[i] = 0.0;
      az[i] = 0.0;
    }

    // Initial accelerations before timestep 0
    computeAccelerations_u2(N);

#pragma omp single
    {
      g_Pot = 0.0;
      g_psum = 0.0;
      g_v2_sum = 0.0;
    }

    for (int step = 0; step < NumTime + 1; step++) {
      // Phase A: Velocity Verlet 1st half-step + zeroing ax/ay/az for the next force pass.
#pragma omp for schedule(static)
      for (int i = 0; i < N; i++) {
        double axi = ax[i];
        double ayi = ay[i];
        double azi = az[i];
        ax[i] = 0.0;
        ay[i] = 0.0;
        az[i] = 0.0;

        volatile double dx = vx[i] * dt;
        volatile double dy = vy[i] * dt;
        volatile double dz = vz[i] * dt;
        volatile double d2x = half_dt2 * axi;
        volatile double d2y = half_dt2 * ayi;
        volatile double d2z = half_dt2 * azi;
        volatile double dvx = half_dt * axi;
        volatile double dvy = half_dt * ayi;
        volatile double dvz = half_dt * azi;

        rx[i] += dx + d2x;
        ry[i] += dy + d2y;
        rz[i] += dz + d2z;

        vx[i] += dvx;
        vy[i] += dvy;
        vz[i] += dvz;
      }

      // Phase B: Pairwise Lennard-Jones forces + potential energy (triangular, Newton's 3rd law)
      computeAccelerations_u2(N);

      // Phase C: Velocity Verlet 2nd half-step + elastic walls + fused v^2 sum (MSV & Kinetic)
#pragma omp for reduction(+ : g_psum, g_v2_sum) schedule(static)
      for (int i = 0; i < N; i++) {
        volatile double dvx = half_dt * ax[i];
        volatile double dvy = half_dt * ay[i];
        volatile double dvz = half_dt * az[i];

        double vxi = vx[i] + dvx;
        double vyi = vy[i] + dvy;
        double vzi = vz[i] + dvz;

        double rxi = rx[i];
        double ryi = ry[i];
        double rzi = rz[i];

        if (rxi < 0.0 || rxi >= L) {
          vxi = -vxi;
          volatile double dp = wall_factor * fabs(vxi);
          g_psum += dp;
        }
        if (ryi < 0.0 || ryi >= L) {
          vyi = -vyi;
          volatile double dp = wall_factor * fabs(vyi);
          g_psum += dp;
        }
        if (rzi < 0.0 || rzi >= L) {
          vzi = -vzi;
          volatile double dp = wall_factor * fabs(vzi);
          g_psum += dp;
        }

        vx[i] = vxi;
        vy[i] = vyi;
        vz[i] = vzi;

        g_v2_sum += vxi * vxi + vyi * vyi + vzi * vzi;
      }

      // Phase D: Scalar observables, output, and reset of reduction accumulators
#pragma omp single
      {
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
          fflush(stdout);
        }

        Press = (g_psum * inv_area) * PressFac;
        mvs = g_v2_sum * inv_N;
        KE = half_m * g_v2_sum;
        // Triangular loop counts each unordered pair (i < j) once -> factor 8.0 * epsilon
        PE = 8.0 * epsilon * g_Pot;

        Temp = mvs * temp_scale;
        gc = (Press * gc_scale) / Temp;
        Z = (Press * Z_scale) / Temp;

        Tavg += Temp;
        Pavg += Press;

        fprintf(ofp, "  %8.4e  %20.8f  %20.8f %20.8f  %20.8f  %20.8f \n",
                step * dt_SI, Temp, Press, KE, PE, KE + PE);

        g_Pot = 0.0;
        g_psum = 0.0;
        g_v2_sum = 0.0;
      }
    }
  } // end single OpenMP parallel region

  const double t_sim_end = omp_get_wtime();

  Pavg /= NumTime;
  Tavg /= NumTime;
  Z = (Pavg * Z_scale) / Tavg;
  gc = (Pavg * gc_scale) / Tavg;
  const int final_i = NumTime + 1;

  fprintf(afp, "  Total Time (s)      T (K)               P (Pa)      PV/nT "
               "(J/(mol K))         Z           V (m^3)              N\n");
  fprintf(afp,
          " --------------   -----------        ---------------   "
          "--------------   ---------------   ------------   -----------\n");
  fprintf(afp,
          "  %8.4e  %15.5f       %15.5f     %10.5f       %10.5f        %10.5e  "
          "       %i\n",
          final_i * dt_SI, Tavg, Pavg, gc, Z, VolSI, N);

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

  fprintf(stderr, "MD_OMP_TIMING N=%d threads=%d sim_time_s=%.6f\n",
          N, omp_get_max_threads(), t_sim_end - t_sim_start);

  fclose(tfp);
  fclose(ofp);
  fclose(afp);
  freeArrays();

  return 0;
}

void initialize() {
  int n, p, i, j, k;
  double pos;

  n = (int)ceil(pow(N, 1.0 / 3.0));
  pos = L / n;

  p = 0;
  for (i = 0; i < n; i++) {
    for (j = 0; j < n; j++) {
      for (k = 0; k < n; k++) {
        if (p < N) {
          rx[p] = (i + 0.5) * pos;
          ry[p] = (j + 0.5) * pos;
          rz[p] = (k + 0.5) * pos;
        }
        p++;
      }
    }
  }

  initializeVelocities();
}

void initializeVelocities() {
  for (int i = 0; i < N; i++) {
    vx[i] = gaussdist();
    vy[i] = gaussdist();
    vz[i] = gaussdist();
  }

  double vCMx = 0.0, vCMy = 0.0, vCMz = 0.0;
  for (int i = 0; i < N; i++) {
    vCMx += m * vx[i];
    vCMy += m * vy[i];
    vCMz += m * vz[i];
  }

  const double inv_Nm = 1.0 / (N * m);
  vCMx *= inv_Nm;
  vCMy *= inv_Nm;
  vCMz *= inv_Nm;

  double vSqdSum = 0.0;
  for (int i = 0; i < N; i++) {
    double vxi = vx[i] - vCMx;
    double vyi = vy[i] - vCMy;
    double vzi = vz[i] - vCMz;

    vx[i] = vxi;
    vy[i] = vyi;
    vz[i] = vzi;

    vSqdSum += vxi * vxi + vyi * vyi + vzi * vzi;
  }

  const double lambda = sqrt(3.0 * (N - 1) * Tinit / vSqdSum);
  for (int i = 0; i < N; i++) {
    vx[i] *= lambda;
    vy[i] *= lambda;
    vz[i] *= lambda;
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
