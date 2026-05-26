#include "my_syrk.h"

static float get_a_s(enum CBLAS_ORDER order, enum CBLAS_TRANSPOSE trans,
                     const float *A, int lda, int i, int l) {
    /* op(A) is always N x K.
       If trans == NoTrans, op(A)(i,l)=A(i,l).
       If trans == Trans,   op(A)(i,l)=A(l,i). */
    int row = (trans == CblasNoTrans) ? i : l;
    int col = (trans == CblasNoTrans) ? l : i;
    return (order == CblasRowMajor) ? A[row * lda + col] : A[row + col * lda];
}

static double get_a_d(enum CBLAS_ORDER order, enum CBLAS_TRANSPOSE trans,
                      const double *A, int lda, int i, int l) {
    int row = (trans == CblasNoTrans) ? i : l;
    int col = (trans == CblasNoTrans) ? l : i;
    return (order == CblasRowMajor) ? A[row * lda + col] : A[row + col * lda];
}

static float get_c_s(enum CBLAS_ORDER order, const float *C, int ldc, int i, int j) {
    return (order == CblasRowMajor) ? C[i * ldc + j] : C[i + j * ldc];
}

static void set_c_s(enum CBLAS_ORDER order, float *C, int ldc, int i, int j, float value) {
    if (order == CblasRowMajor) C[i * ldc + j] = value;
    else C[i + j * ldc] = value;
}

static double get_c_d(enum CBLAS_ORDER order, const double *C, int ldc, int i, int j) {
    return (order == CblasRowMajor) ? C[i * ldc + j] : C[i + j * ldc];
}

static void set_c_d(enum CBLAS_ORDER order, double *C, int ldc, int i, int j, double value) {
    if (order == CblasRowMajor) C[i * ldc + j] = value;
    else C[i + j * ldc] = value;
}

void my_cblas_ssyrk(const enum CBLAS_ORDER Order,
                    const enum CBLAS_UPLO Uplo,
                    const enum CBLAS_TRANSPOSE Trans,
                    const int N,
                    const int K,
                    const float alpha,
                    const float *A,
                    const int lda,
                    const float beta,
                    float *C,
                    const int ldc) {
    if (N < 0 || K < 0 || A == 0 || C == 0) return;

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            int in_triangle = (Uplo == CblasUpper) ? (j >= i) : (j <= i);
            if (!in_triangle) continue;

            float sum = 0.0f;
            for (int l = 0; l < K; ++l) {
                sum += get_a_s(Order, Trans, A, lda, i, l) *
                       get_a_s(Order, Trans, A, lda, j, l);
            }
            float old_value = get_c_s(Order, C, ldc, i, j);
            set_c_s(Order, C, ldc, i, j, alpha * sum + beta * old_value);
        }
    }
}

void my_cblas_dsyrk(const enum CBLAS_ORDER Order,
                    const enum CBLAS_UPLO Uplo,
                    const enum CBLAS_TRANSPOSE Trans,
                    const int N,
                    const int K,
                    const double alpha,
                    const double *A,
                    const int lda,
                    const double beta,
                    double *C,
                    const int ldc) {
    if (N < 0 || K < 0 || A == 0 || C == 0) return;

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            int in_triangle = (Uplo == CblasUpper) ? (j >= i) : (j <= i);
            if (!in_triangle) continue;

            double sum = 0.0;
            for (int l = 0; l < K; ++l) {
                sum += get_a_d(Order, Trans, A, lda, i, l) *
                       get_a_d(Order, Trans, A, lda, j, l);
            }
            double old_value = get_c_d(Order, C, ldc, i, j);
            set_c_d(Order, C, ldc, i, j, alpha * sum + beta * old_value);
        }
    }
}
