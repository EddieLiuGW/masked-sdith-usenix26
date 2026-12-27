#ifndef GF256_SDITH_ARITHMETIC_GF256_H_
#define GF256_SDITH_ARITHMETIC_GF256_H_

#ifdef __cplusplus
#include <cstdint>
#define EXPORT extern "C"
#define EXPORT_DECL extern "C"
#else
#define EXPORT
#define EXPORT_DECL extern
#include <stdint.h>
#endif

#ifdef SDITH_USE_MASKED_SK
EXPORT void gf256_vec_mat128cols_muladd_ct_masked(
    void* vz_s0, void* vz_s1,
    void const* vx_s0, void const* vx_s1,
    void const* my, uint64_t m);

EXPORT void gf256_vec_mat16cols_muladd_ct_masked(
    void* vz_s0, void* vz_s1,
    void const* vx_s0, void const* vx_s1,
    void const* my, uint64_t m);
#endif

EXPORT void gf256_init(__attribute__((unused)) __attribute__((unused)) uint8_t verbose);


EXPORT uint8_t mul_gf256_naive(uint8_t x, uint8_t y);

EXPORT uint32_t mul_gf2p24_naive(uint32_t x, uint32_t y);

EXPORT uint8_t mul_gf256_table(uint8_t x, uint8_t y);







EXPORT_DECL void (*gf256_vec_mat16cols_muladd)(void* vz, void const* vx, void const* my, uint64_t m);






EXPORT_DECL void (*gf256_vec_mat16cols_muladd_ct)(void* vz, void const* vx, void const* my, uint64_t m);


EXPORT void gf256_vec_mat16cols_muladd_ref_ct(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat16cols_muladd_avx2(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat16cols_muladd_polytable_avx2_ct(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat16cols_muladd_gfni_ct(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat16cols_muladd_pclmul_ct(void* vz, void const* vx, void const* my, uint64_t m);







EXPORT_DECL void (*gf256_vec_mat128cols_muladd)(void* vz, void const* vx, void const* my, uint64_t m);






EXPORT_DECL void (*gf256_vec_mat128cols_muladd_ct)(void* vz, void const* vx, void const* my, uint64_t m);


EXPORT void gf256_vec_mat128cols_muladd_ref_ct(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat128cols_muladd_avx2(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat128cols_muladd_polytable_avx2_ct(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat128cols_muladd_gfni_ct(void* vz, void const* vx, void const* my, uint64_t m);

EXPORT void gf256_vec_mat128cols_muladd_pclmul_ct(void* vz, void const* vx, void const* my, uint64_t m);

#define SDITH_GEN_GF256 0x41

EXPORT_DECL uint8_t const* sdith_gf256_dexp_table;
EXPORT_DECL uint8_t const* sdith_gf256_dlog_table;



EXPORT uint8_t gf256_dlog(uint8_t x);

EXPORT uint8_t gf256_pow(uint8_t x, uint8_t p);

EXPORT void gf256_create_log_tables();


#endif
