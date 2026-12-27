#ifndef PARAM_H
#define PARAM_H

#include <stdint.h>

#ifndef SUPERCOP
#ifndef CAT_1
#ifndef CAT_3
#ifndef CAT_5
#define CAT_1
#endif
#endif
#endif
#endif

#ifdef CAT_1
#define PARAM_m 242
#define PARAM_k 126
#define PARAM_w 87
#define PARAM_d 1
#define PARAM_t 3
#define PARAM_tau 17
#define PARAM_D   8
#define PARAM_seed_size 16
#define PARAM_rho_size 16
#define PARAM_salt_size 32
#define PARAM_commit_size 32
#define PARAM_hash_size 32
#define PARAM_fpoint_size 4
#endif

#ifdef CAT_3
#define PARAM_m 376
#define PARAM_k 220
#define PARAM_w 114
#define PARAM_d 2
#define PARAM_t 3
#define PARAM_tau 26
#define PARAM_D   8
#define PARAM_seed_size 24
#define PARAM_rho_size 24
#define PARAM_salt_size 48
#define PARAM_commit_size 48
#define PARAM_hash_size 48
#define PARAM_fpoint_size 4
#endif

#ifdef CAT_5
#define PARAM_m 494
#define PARAM_k 282
#define PARAM_w 156
#define PARAM_d 2
#define PARAM_t 4
#define PARAM_tau 34
#define PARAM_D   8
#define PARAM_seed_size 32
#define PARAM_rho_size 32
#define PARAM_salt_size 64
#define PARAM_commit_size 64
#define PARAM_hash_size 64
#define PARAM_fpoint_size 4
#endif




#define IDS_3_ROUND






#define PAR_wd (PARAM_w/PARAM_d)
#define PAR_y_size (PARAM_m-PARAM_k)
#define PAR_ha_nslice ((PAR_y_size+127u)/128u)
#define PAR_md (PARAM_m/PARAM_d)
#define PAR_POW_iter (PARAM_D)
#if (PARAM_fpoint_size >= 4u)
#define PAR_fpoint_mask UINT32_C(0xFFFFFFFF)
#else
#define PAR_fpoint_mask ((uint32_t)((UINT64_C(1) << (PARAM_fpoint_size * 8u)) - 1u))
#endif

#endif
