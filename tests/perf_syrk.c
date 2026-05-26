#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <cblas.h>
#include "my_syrk.h"

static double now_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void fill_float(float *x, size_t count) {
    for (size_t i = 0; i < count; ++i) x[i] = (float)((int)(i % 23) - 11) * 0.01f;
}

static void fill_double(double *x, size_t count) {
    for (size_t i = 0; i < count; ++i) x[i] = (double)((int)(i % 23) - 11) * 0.01;
}

static double geometric_mean(const double *x, int n) {
    double sum_log = 0.0;
    for (int i = 0; i < n; ++i) {
        double v = x[i] > 1e-12 ? x[i] : 1e-12;
        sum_log += log(v);
    }
    return exp(sum_log / n);
}

static void run_float(int n, int k, int runs) {
    int lda = k;
    int ldc = n;
    size_t asz = (size_t)n * (size_t)k;
    size_t csz = (size_t)n * (size_t)n;
    float *A = (float *)malloc(asz * sizeof(float));
    float *C0 = (float *)malloc(csz * sizeof(float));
    float *C1 = (float *)malloc(csz * sizeof(float));
    float *C2 = (float *)malloc(csz * sizeof(float));
    double *my_times = (double *)calloc((size_t)runs, sizeof(double));
    double *ob_times = (double *)calloc((size_t)runs, sizeof(double));
    double *rel = (double *)calloc((size_t)runs, sizeof(double));
    if (!A || !C0 || !C1 || !C2 || !my_times || !ob_times || !rel) {
        fprintf(stderr, "Allocation failed\n");
        exit(2);
    }
    fill_float(A, asz);
    fill_float(C0, csz);

    for (int r = 0; r < runs; ++r) {
        memcpy(C1, C0, csz * sizeof(float));
        double t1 = now_seconds();
        my_cblas_ssyrk(CblasRowMajor, CblasUpper, CblasNoTrans, n, k, 1.0f, A, lda, 0.0f, C1, ldc);
        double t2 = now_seconds();
        my_times[r] = t2 - t1;

        memcpy(C2, C0, csz * sizeof(float));
        t1 = now_seconds();
        cblas_ssyrk(CblasRowMajor, CblasUpper, CblasNoTrans, n, k, 1.0f, A, lda, 0.0f, C2, ldc);
        t2 = now_seconds();
        ob_times[r] = t2 - t1;

        rel[r] = (ob_times[r] / my_times[r]) * 100.0;
        printf("run=%02d type=float n=%d k=%d my_time=%.6f openblas_time=%.6f relative_percent=%.6f\n",
               r + 1, n, k, my_times[r], ob_times[r], rel[r]);
    }

    printf("summary type=float n=%d k=%d runs=%d my_gmean=%.6f openblas_gmean=%.6f relative_gmean_percent=%.6f\n",
           n, k, runs, geometric_mean(my_times, runs), geometric_mean(ob_times, runs), geometric_mean(rel, runs));

    free(A); free(C0); free(C1); free(C2); free(my_times); free(ob_times); free(rel);
}

static void run_double(int n, int k, int runs) {
    int lda = k;
    int ldc = n;
    size_t asz = (size_t)n * (size_t)k;
    size_t csz = (size_t)n * (size_t)n;
    double *A = (double *)malloc(asz * sizeof(double));
    double *C0 = (double *)malloc(csz * sizeof(double));
    double *C1 = (double *)malloc(csz * sizeof(double));
    double *C2 = (double *)malloc(csz * sizeof(double));
    double *my_times = (double *)calloc((size_t)runs, sizeof(double));
    double *ob_times = (double *)calloc((size_t)runs, sizeof(double));
    double *rel = (double *)calloc((size_t)runs, sizeof(double));
    if (!A || !C0 || !C1 || !C2 || !my_times || !ob_times || !rel) {
        fprintf(stderr, "Allocation failed\n");
        exit(2);
    }
    fill_double(A, asz);
    fill_double(C0, csz);

    for (int r = 0; r < runs; ++r) {
        memcpy(C1, C0, csz * sizeof(double));
        double t1 = now_seconds();
        my_cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, n, k, 1.0, A, lda, 0.0, C1, ldc);
        double t2 = now_seconds();
        my_times[r] = t2 - t1;

        memcpy(C2, C0, csz * sizeof(double));
        t1 = now_seconds();
        cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, n, k, 1.0, A, lda, 0.0, C2, ldc);
        t2 = now_seconds();
        ob_times[r] = t2 - t1;

        rel[r] = (ob_times[r] / my_times[r]) * 100.0;
        printf("run=%02d type=double n=%d k=%d my_time=%.6f openblas_time=%.6f relative_percent=%.6f\n",
               r + 1, n, k, my_times[r], ob_times[r], rel[r]);
    }

    printf("summary type=double n=%d k=%d runs=%d my_gmean=%.6f openblas_gmean=%.6f relative_gmean_percent=%.6f\n",
           n, k, runs, geometric_mean(my_times, runs), geometric_mean(ob_times, runs), geometric_mean(rel, runs));

    free(A); free(C0); free(C1); free(C2); free(my_times); free(ob_times); free(rel);
}

int main(int argc, char **argv) {
    int n = 1200;
    int k = 1200;
    int runs = 10;
    const char *type = "double";

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--n") == 0 && i + 1 < argc) n = atoi(argv[++i]);
        else if (strcmp(argv[i], "--k") == 0 && i + 1 < argc) k = atoi(argv[++i]);
        else if (strcmp(argv[i], "--runs") == 0 && i + 1 < argc) runs = atoi(argv[++i]);
        else if (strcmp(argv[i], "--type") == 0 && i + 1 < argc) type = argv[++i];
        else {
            fprintf(stderr, "Usage: %s [--type float|double] [--n N] [--k K] [--runs R]\n", argv[0]);
            return 2;
        }
    }

    if (n <= 0 || k <= 0 || runs <= 0) {
        fprintf(stderr, "N, K and runs must be positive\n");
        return 2;
    }

    printf("Performance test for SYRK. Input generation is done before timing.\n");
    printf("Parameters: type=%s n=%d k=%d runs=%d\n", type, n, k, runs);
    const char *threads = getenv("OPENBLAS_NUM_THREADS");
    printf("OPENBLAS_NUM_THREADS=%s\n", threads ? threads : "not set");

    if (strcmp(type, "float") == 0) run_float(n, k, runs);
    else if (strcmp(type, "double") == 0) run_double(n, k, runs);
    else {
        fprintf(stderr, "Unknown type: %s\n", type);
        return 2;
    }
    return 0;
}
