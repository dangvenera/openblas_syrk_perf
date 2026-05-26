#ifndef MY_SYRK_H
#define MY_SYRK_H

#include <cblas.h>

#ifdef __cplusplus
extern "C" {
#endif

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
                    const int ldc);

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
                    const int ldc);

#ifdef __cplusplus
}
#endif

#endif
