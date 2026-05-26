#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cblas.h>
#include "my_syrk.h"

static int total_tests = 0;
static int failed_tests = 0;

static int lda_for(enum CBLAS_ORDER order, enum CBLAS_TRANSPOSE trans, int n, int k, int pad) {
    if (order == CblasRowMajor) {
        return (trans == CblasNoTrans) ? (k + pad) : (n + pad);
    }
    return (trans == CblasNoTrans) ? (n + pad) : (k + pad);
}

static int a_size_for(enum CBLAS_ORDER order, enum CBLAS_TRANSPOSE trans, int n, int k, int lda) {
    if (order == CblasRowMajor) {
        int rows = (trans == CblasNoTrans) ? n : k;
        return rows * lda;
    }
    int cols = (trans == CblasNoTrans) ? k : n;
    return cols * lda;
}

static int c_size_for(int n, int ldc) {
    return n * ldc;
}

static double get_c_value_d(enum CBLAS_ORDER order, const double *C, int ldc, int i, int j) {
    return (order == CblasRowMajor) ? C[i * ldc + j] : C[i + j * ldc];
}

static float get_c_value_s(enum CBLAS_ORDER order, const float *C, int ldc, int i, int j) {
    return (order == CblasRowMajor) ? C[i * ldc + j] : C[i + j * ldc];
}

static void fill_float(float *x, int count, float shift) {
    for (int i = 0; i < count; ++i) {
        x[i] = (float)(((i % 17) - 8) * 0.125f + shift);
    }
}

static void fill_double(double *x, int count, double shift) {
    for (int i = 0; i < count; ++i) {
        x[i] = ((i % 19) - 9) * 0.0625 + shift;
    }
}

static void test_float_case(enum CBLAS_ORDER order, enum CBLAS_UPLO uplo,
                            enum CBLAS_TRANSPOSE trans, int n, int k,
                            float alpha, float beta, int pad) {
    ++total_tests;
    int lda = lda_for(order, trans, n, k, pad);
    int ldc = n + pad;
    int asz = a_size_for(order, trans, n, k, lda);
    int csz = c_size_for(n, ldc);

    float *A = (float *)malloc((size_t)asz * sizeof(float));
    float *C_ref = (float *)malloc((size_t)csz * sizeof(float));
    float *C_my = (float *)malloc((size_t)csz * sizeof(float));
    if (!A || !C_ref || !C_my) {
        fprintf(stderr, "Allocation failed in float test\n");
        exit(2);
    }

    fill_float(A, asz, 0.25f);
    fill_float(C_ref, csz, -0.10f);
    memcpy(C_my, C_ref, (size_t)csz * sizeof(float));

    cblas_ssyrk(order, uplo, trans, n, k, alpha, A, lda, beta, C_ref, ldc);
    my_cblas_ssyrk(order, uplo, trans, n, k, alpha, A, lda, beta, C_my, ldc);

    float max_err = 0.0f;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int in_triangle = (uplo == CblasUpper) ? (j >= i) : (j <= i);
            if (!in_triangle) continue;
            float err = fabsf(get_c_value_s(order, C_ref, ldc, i, j) - get_c_value_s(order, C_my, ldc, i, j));
            if (err > max_err) max_err = err;
        }
    }

    if (max_err > 1e-3f) {
        ++failed_tests;
        printf("FAIL ssyrk order=%d uplo=%d trans=%d n=%d k=%d alpha=%g beta=%g max_err=%g\n",
               order, uplo, trans, n, k, alpha, beta, max_err);
    } else {
        printf("PASS ssyrk order=%d uplo=%d trans=%d n=%d k=%d alpha=%g beta=%g\n",
               order, uplo, trans, n, k, alpha, beta);
    }

    free(A);
    free(C_ref);
    free(C_my);
}

static void test_double_case(enum CBLAS_ORDER order, enum CBLAS_UPLO uplo,
                             enum CBLAS_TRANSPOSE trans, int n, int k,
                             double alpha, double beta, int pad) {
    ++total_tests;
    int lda = lda_for(order, trans, n, k, pad);
    int ldc = n + pad;
    int asz = a_size_for(order, trans, n, k, lda);
    int csz = c_size_for(n, ldc);

    double *A = (double *)malloc((size_t)asz * sizeof(double));
    double *C_ref = (double *)malloc((size_t)csz * sizeof(double));
    double *C_my = (double *)malloc((size_t)csz * sizeof(double));
    if (!A || !C_ref || !C_my) {
        fprintf(stderr, "Allocation failed in double test\n");
        exit(2);
    }

    fill_double(A, asz, 0.125);
    fill_double(C_ref, csz, -0.03125);
    memcpy(C_my, C_ref, (size_t)csz * sizeof(double));

    cblas_dsyrk(order, uplo, trans, n, k, alpha, A, lda, beta, C_ref, ldc);
    my_cblas_dsyrk(order, uplo, trans, n, k, alpha, A, lda, beta, C_my, ldc);

    double max_err = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int in_triangle = (uplo == CblasUpper) ? (j >= i) : (j <= i);
            if (!in_triangle) continue;
            double err = fabs(get_c_value_d(order, C_ref, ldc, i, j) - get_c_value_d(order, C_my, ldc, i, j));
            if (err > max_err) max_err = err;
        }
    }

    if (max_err > 1e-10) {
        ++failed_tests;
        printf("FAIL dsyrk order=%d uplo=%d trans=%d n=%d k=%d alpha=%g beta=%g max_err=%g\n",
               order, uplo, trans, n, k, alpha, beta, max_err);
    } else {
        printf("PASS dsyrk order=%d uplo=%d trans=%d n=%d k=%d alpha=%g beta=%g\n",
               order, uplo, trans, n, k, alpha, beta);
    }

    free(A);
    free(C_ref);
    free(C_my);
}

int main(void) {
    enum CBLAS_ORDER orders[] = { CblasRowMajor, CblasColMajor };
    enum CBLAS_UPLO uplos[] = { CblasUpper, CblasLower };
    enum CBLAS_TRANSPOSE transes[] = { CblasNoTrans, CblasTrans };
    const int ns[] = { 1, 2, 5 };
    const int ks[] = { 1, 3, 4 };

    for (int o = 0; o < 2; ++o) {
        for (int u = 0; u < 2; ++u) {
            for (int t = 0; t < 2; ++t) {
                for (int size_id = 0; size_id < 3; ++size_id) {
                    test_float_case(orders[o], uplos[u], transes[t], ns[size_id], ks[size_id], 1.25f, 0.0f, 2);
                    test_float_case(orders[o], uplos[u], transes[t], ns[size_id], ks[size_id], -0.75f, 0.5f, 3);
                    test_double_case(orders[o], uplos[u], transes[t], ns[size_id], ks[size_id], 1.25, 0.0, 2);
                    test_double_case(orders[o], uplos[u], transes[t], ns[size_id], ks[size_id], -0.75, 0.5, 3);
                }
            }
        }
    }

    printf("\nCorrectness tests: %d total, %d failed\n", total_tests, failed_tests);
    if (failed_tests == 0) {
        printf("RESULT: ALL FUNCTIONAL TESTS PASSED\n");
        return 0;
    }
    printf("RESULT: FUNCTIONAL TESTS FAILED\n");
    return 1;
}
