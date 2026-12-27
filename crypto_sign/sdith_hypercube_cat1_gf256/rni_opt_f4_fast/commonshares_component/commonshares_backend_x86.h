#pragma once






#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif


uint8_t cs_mul_gf256_naive(uint8_t x, uint8_t y);


uint8_t mul_gf256_naive_commonshares_asm(uint8_t a, uint8_t b);


void tensorproduct(uint8_t *a, uint8_t *b, uint8_t *res);
void dotproduct2(uint8_t *input, uint8_t *alpha, uint8_t *res);
void dotproduct(uint8_t *inputoutput, uint8_t *alpha);

void summat(uint8_t *mat, uint8_t *ress);
void summat_inv(uint8_t *mat, uint8_t *ress);

void matproduct(uint8_t *mat, uint8_t *alpha, uint8_t *ress);
void matproduct_inv(uint8_t *mat, uint8_t *alpha, uint8_t *ress);
void matproduct_invalpha(uint8_t *mat, uint8_t *alpha, uint8_t *ress);
void matproduct_oxrsum(uint8_t *mat, uint8_t *alpha, uint8_t *xorv, uint8_t *res);






void Singlemul_testac_ptr(uint8_t *A, uint8_t *B, uint8_t *Out,
                          uint8_t *T, uint8_t *alpha, uint8_t *zs);

#ifdef __cplusplus
}
#endif
