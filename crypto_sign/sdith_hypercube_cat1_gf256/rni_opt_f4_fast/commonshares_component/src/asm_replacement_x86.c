


#include <stdint.h>

#ifndef Order
#define Order 1
#endif







uint8_t cs_mul_gf256_naive(uint8_t x, uint8_t y) {
    static const uint16_t B = 0x11b;
    uint16_t xx = x;
    uint16_t r = 0;
    for (uint8_t i = 0; i < 8; ++i) {
        r ^= (uint16_t)(-(int16_t)((y >> i) & 1)) & (uint16_t)(xx << i);
    }
    for (int i = 15; i >= 8; --i) {
        r ^= (uint16_t)(-(int16_t)((r >> i) & 1)) & (uint16_t)(B << (i - 8));
    }
    return (uint8_t)r;
}


uint8_t cs_mul_gf256_naive_asm(uint8_t a, uint8_t b) {
    return cs_mul_gf256_naive(a, b);
}




void tensorproduct(uint8_t *a, uint8_t *b, uint8_t *res) {

    res[0] = cs_mul_gf256_naive(a[0], b[0]);
}

void dotproduct2(uint8_t *input, uint8_t *alpha, uint8_t *res) {

    res[0] = cs_mul_gf256_naive(input[0], alpha[0]);
}

void dotproduct(uint8_t *inputoutput, uint8_t *alpha) {

    inputoutput[0] = cs_mul_gf256_naive(inputoutput[0], alpha[0]);
}

void summat(uint8_t *mat, uint8_t *ress) {

    ress[0] = mat[0];
}

void summat_inv(uint8_t *mat, uint8_t *ress) {

    ress[0] = mat[0];
}

void matproduct(uint8_t *mat, uint8_t *alpha, uint8_t *ress) {

    ress[0] = cs_mul_gf256_naive(mat[0], alpha[0]);
}

void matproduct_inv(uint8_t *mat, uint8_t *alpha, uint8_t *ress) {

    ress[0] = cs_mul_gf256_naive(mat[0], alpha[0]);
}

void matproduct_invalpha(uint8_t *mat, uint8_t *alpha, uint8_t *ress) {

    uint8_t tmp = cs_mul_gf256_naive(mat[0], alpha[0]);
    ress[0] = cs_mul_gf256_naive(alpha[0], tmp);
}

void matproduct_oxrsum(uint8_t *mat, uint8_t *alpha, uint8_t *xorv, uint8_t *res) {




    uint8_t s = (uint8_t)( cs_mul_gf256_naive(mat[0], alpha[0]) ^ xorv[0]);
    *res = s;
}















void Singlemul_testac_ptr(uint8_t *A, uint8_t *B, uint8_t *Out,
                          uint8_t *T, uint8_t *alpha, uint8_t *zs) {
    uint8_t a_hat = A[0];
    uint8_t b_hat = B[0];

    uint8_t t1 = T[0];
    uint8_t t2 = T[1];
    uint8_t t3 = T[2];
    uint8_t t4 = T[3];

    uint8_t zs0 = zs[0];
    uint8_t zs1 = zs[Order];

    uint8_t a1 = (uint8_t)(a_hat ^ t1);
    uint8_t b1 = (uint8_t)(b_hat ^ t2);

    uint8_t out = cs_mul_gf256_naive(a1, b1);

    uint8_t tmp = (uint8_t)(t3 ^ cs_mul_gf256_naive(a1, zs1) ^ cs_mul_gf256_naive(b1, zs0));
    out = (uint8_t)(out ^ cs_mul_gf256_naive(tmp, alpha[0]));

    out = (uint8_t)(out ^ t4);

    Out[0] = out;
}
