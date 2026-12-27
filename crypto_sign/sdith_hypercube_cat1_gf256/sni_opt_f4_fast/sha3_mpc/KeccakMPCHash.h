/*
The eXtended Keccak Code Package (XKCP)
https://github.com/XKCP/XKCP

Keccak, designed by Guido Bertoni, Joan Daemen, Michaël Peeters and Gilles Van Assche.

Implementation by the designers, hereby denoted as "the implementer".

For more information, feedback or questions, please refer to the Keccak Team website:
https://keccak.team/

To the extent possible under law, the implementer has waived all copyright
and related or neighboring rights to the source code in this file.
http://creativecommons.org/publicdomain/zero/1.0/
*/

#ifndef _KeccakMPCHashInterface_h_
#define _KeccakMPCHashInterface_h_

#include "config.h"
#ifdef XKCP_has_MaskedKeccakP1600

#include <stdint.h>
#include <string.h>
#include "KeccakMPCSponge.h"

#ifndef _Keccak_BitTypes_
#define _Keccak_BitTypes_
typedef uint8_t BitSequence;
typedef size_t BitLength;
#endif

typedef enum { KECCAKMPC_SUCCESS = 0, KECCAKMPC_FAIL = 1, KECCAKMPC_BAD_HASHLEN = 2 } MPCHashReturn;

typedef struct {
    KeccakMaskedWidth1600_MaskedSpongeInstance sponge;
    unsigned int fixedOutputLength;
    unsigned char delimitedSuffixShares[4];
    unsigned int shareCount;
} KeccakMPC_HashInstance;

MPCHashReturn KeccakMPC_HashInitialize(KeccakMPC_HashInstance *hashInstance, unsigned int rate, unsigned int capacity, unsigned int hashbitlen, unsigned char delimitedSuffix, unsigned int shareCount);


#define KeccakMPC_HashInitialize_2SHARE_SHAKE256(hashInstance)        KeccakMPC_HashInitialize(hashInstance, 1088,  512,   0, 0x1F, 2)
#define KeccakMPC_HashInitialize_2SHARE_SHAKE128(hashInstance)        KeccakMPC_HashInitialize(hashInstance, 1344,  256,   0, 0x1F, 2)


#define KeccakMPC_HashInitialize_2SHARE_SHA3_256(hashInstance)        KeccakMPC_HashInitialize(hashInstance, 1088,  512, 256, 0x06, 2)
#define KeccakMPC_HashInitialize_2SHARE_SHA3_384(hashInstance)        KeccakMPC_HashInitialize(hashInstance,  832,  768, 384, 0x06, 2)
#define KeccakMPC_HashInitialize_2SHARE_SHA3_512(hashInstance)        KeccakMPC_HashInitialize(hashInstance,  576, 1024, 512, 0x06, 2)

MPCHashReturn KeccakMPC_HashUpdate(KeccakMPC_HashInstance *hashInstance, BitSequence **data, BitLength databitlen);
MPCHashReturn KeccakMPC_HashFinal(KeccakMPC_HashInstance *hashInstance, BitSequence **hashvals);
MPCHashReturn KeccakMPC_HashSqueeze(KeccakMPC_HashInstance *hashInstance, BitSequence **data, BitLength databitlen);

#else
#error This requires a Masked mpc implementation of Keccak-p[1600]
#endif

#endif
