















#ifndef SDITH_SHA3_MPC_CONFIG_H
#define SDITH_SHA3_MPC_CONFIG_H


#if !defined(SDITH_KECCAK_MASK_NONE) && !defined(SDITH_KECCAK_IND_SECURE) && \
    !defined(SDITH_KECCAK_SNI_SECURE) && !defined(SDITH_KECCAK_DOM_SECURE)
#define SDITH_KECCAK_IND_SECURE
#endif

#if defined(SDITH_KECCAK_MASK_NONE)
#define KECCAK_MASK_NONE
#endif

#if defined(SDITH_KECCAK_SNI_SECURE)
#define KECCAK_MASK_ALL
#define KECCAK_SNI_SECURE
#endif

#if defined(SDITH_KECCAK_DOM_SECURE)
#define KECCAK_MASK_ALL
#define KECCAK_DOM_SECURE
#endif


#if defined(SDITH_KECCAK_IND_SECURE)
#define KECCAK_MASK_ALL
#endif

#if defined(SDITH_KECCAK_MASK_PUBLIC)
#define KECCAK_MASK_PUBLIC
#endif

#if defined(SDITH_KECCAK_REDUCED_ROUNDS)
#define KECCAK_REDUCED_ROUNDS
#endif

#if defined(SDITH_KECCAK_MASK_HALF)
#undef KECCAK_MASK_ALL
#define KECCAK_MASK_HALF
#endif

#define XKCP_has_Sponge_Keccak
#define XKCP_has_FIPS202
#define XKCP_has_KeccakP1600
#define XKCP_has_MaskedKeccakP1600

#endif
