#ifndef SIMPLE_EXAMPLE_SDITH_ARITHMETIC_GF2P32_H_
#define SIMPLE_EXAMPLE_SDITH_ARITHMETIC_GF2P32_H_

#include "gf256.h"

#ifdef __cplusplus
#include <cstdint>
#define EXPORT extern "C"
#define EXPORT_DECL extern "C"
#else
#include <stdint.h>
#define EXPORT
#define EXPORT_DECL extern
#endif






#define SDITH_GEN_GF2P32 0x8d1f8c20
#define SDITH_GEN_GF2P16 0x118a
#define SDITH_IRRED_CST_GF2P16 0x20
#define SDITH_IRRED_CST_GF2P32 0x2000


EXPORT_DECL uint32_t (*gf2p32_mul_ct)(uint32_t x, uint32_t y);


EXPORT_DECL uint32_t (*gf2p32_mul)(uint32_t x, uint32_t y);


EXPORT void gf2p32_mul_init();




EXPORT uint16_t gf2p16_mul_naive(uint16_t x, uint16_t y);


EXPORT uint32_t gf2p32_mul_naive(uint32_t x, uint32_t y);


EXPORT uint32_t gf2p32_pow_naive(uint32_t x, uint64_t n);







EXPORT uint32_t gf2p32_dlog(uint32_t x);
EXPORT uint32_t gf2p32_dexp(uint32_t x);

EXPORT uint32_t gf2p32_dlog_pow_l32(uint32_t logx, uint32_t p);
EXPORT uint32_t gf2p32_dlog_mul_l32_l32(uint32_t logx, uint32_t logy);


EXPORT void create_gf2p32_log_tables();

#endif
