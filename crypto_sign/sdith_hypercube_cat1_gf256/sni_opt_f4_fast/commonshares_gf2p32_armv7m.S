#if defined(__arm__) && defined(__GNUC__) && \
    (defined(__ARM_ARCH_7M__) || defined(__ARM_ARCH_7EM__))

.syntax unified
.cpu cortex-m4
.thumb
.text
.align 2
















.macro GF32_XTIME4_INPLACE xreg, treg, ureg
    movw    \ureg, #0x8080
    movt    \ureg, #0x8080
    and.w   \treg, \xreg, \ureg

    movw    \ureg, #0x7f7f
    movt    \ureg, #0x7f7f
    and.w   \xreg, \xreg, \ureg
    lsl.w   \xreg, \xreg, #1

    lsr.w   \treg, \treg, #7

    lsl.w   \ureg, \treg, #1
    eor.w   \ureg, \ureg, \treg
    eor.w   \ureg, \ureg, \treg, lsl #3
    eor.w   \ureg, \ureg, \treg, lsl #4

    eor.w   \xreg, \xreg, \ureg
.endm

.macro GF32_MUL_BETA4_INPLACE xreg, treg, ureg
    GF32_XTIME4_INPLACE \xreg, \treg, \ureg
    GF32_XTIME4_INPLACE \xreg, \treg, \ureg
    GF32_XTIME4_INPLACE \xreg, \treg, \ureg
    GF32_XTIME4_INPLACE \xreg, \treg, \ureg
    GF32_XTIME4_INPLACE \xreg, \treg, \ureg
.endm


.macro GF32_MUL_U_FROM_R5
    mov     r0, r5

    lsr.w   r2, r0, #8
    GF32_MUL_BETA4_INPLACE r2, r3, r12

    movw    r12, #0x00ff
    movt    r12, #0x00ff
    and.w   r2, r2, r12

    eor.w   r3, r0, r0, lsr #8
    and.w   r3, r3, r12

    orr.w   r0, r2, r3, lsl #8
.endm


.macro GF32_MUL_V_FROM_R5
    lsr.w   r2, r5, #16

    lsr.w   r3, r2, #8
    GF32_MUL_BETA4_INPLACE r3, r0, r12
    GF32_MUL_BETA4_INPLACE r3, r0, r12

    eor.w   r0, r2, r2, lsr #8
    GF32_MUL_BETA4_INPLACE r0, r2, r12

    uxtb    r3, r3
    uxtb    r0, r0
    orr.w   r0, r3, r0, lsl #8

    eor.w   r12, r5, r5, lsr #16
    uxth    r12, r12
    orr.w   r0, r0, r12, lsl #16
.endm

.macro GF32_MUL_FLAT_BLOCK
    movs    r3, #8
.Lgf32_flat_block_loop\@:
    and.w   r2, r6, #1
    rsbs    r2, r2, #0
    and.w   r2, r2, r0
    eors    r7, r7, r2

    lsrs    r6, r6, #1
    subs    r3, r3, #1
    beq     .Lgf32_flat_block_done\@

    GF32_XTIME4_INPLACE r0, r2, r12
    b       .Lgf32_flat_block_loop\@
.Lgf32_flat_block_done\@:
.endm

.macro GF32_MUL_FLAT_INLINE
    mov     r5, r0
    mov     r6, r1
    movs    r7, #0

    mov     r0, r5
    GF32_MUL_FLAT_BLOCK

    GF32_MUL_U_FROM_R5
    GF32_MUL_FLAT_BLOCK

    GF32_MUL_V_FROM_R5
    GF32_MUL_FLAT_BLOCK

    GF32_MUL_U_FROM_R5
    mov     r5, r0
    GF32_MUL_V_FROM_R5
    GF32_MUL_FLAT_BLOCK

    mov     r0, r7
.endm

.global cs_gf2p32_mul_armv7m
.type cs_gf2p32_mul_armv7m, %function
cs_gf2p32_mul_armv7m:
    push    {r5-r7, lr}
    GF32_MUL_FLAT_INLINE
    pop     {r5-r7, pc}
.size cs_gf2p32_mul_armv7m, .-cs_gf2p32_mul_armv7m


/* Register-only 1-SNI ISW multiplication in GF(2^32).
 * Computes c0 = t00 ^ r and c1 = (((r ^ t01) ^ t10) ^ t11) in r11 with interleaved
 * prologue and register scrubs between calls (0 extra RNG bytes, -16B stack, ~break-even cycles).
 * Stack layout after push {r4-r11, lr} (9 words = 36 bytes):
 *   [sp, #36] = r, [sp, #40] = uint32_t *c0, [sp, #44] = uint32_t *c1
 */
.global sdith_gf2p32_sni_mul_2share_armv7m
.type sdith_gf2p32_sni_mul_2share_armv7m, %function
sdith_gf2p32_sni_mul_2share_armv7m:
    push    {r4-r11, lr}
    mov     r4, r0              @ a0
    mov     r9, r2              @ b0
    ldr     r11, [sp, #36]      @ r (breaks ALU transition between share0 and share1 moves)
    mov     r8, r1              @ a1
    mov     r10, r3             @ b1

    @ Call 1: t00 = a0 * b0 -> c0 = t00 ^ r (stored directly to *c0)
    mov     r0, r4
    mov     r1, r9
    GF32_MUL_FLAT_INLINE
    eors    r0, r0, r11
    ldr     r1, [sp, #40]
    str     r0, [r1]

    @ Scrub working registers to break r1 (b0->b1) and r0/r5 transitions
    movs    r1, #0
    movs    r0, #0
    movs    r5, #0
    movs    r2, #0
    movs    r3, #0
    mov     r12, r0

    @ Call 2: t01 = a0 * b1 -> r11 = r ^ t01 (1-SNI masked accumulator)
    mov     r0, r4
    mov     r1, r10
    GF32_MUL_FLAT_INLINE
    eors    r11, r11, r0

    movs    r1, #0
    movs    r0, #0
    movs    r5, #0
    movs    r2, #0
    movs    r3, #0
    mov     r12, r0

    @ Call 3: t10 = a1 * b0 -> r11 = (r ^ t01) ^ t10
    mov     r0, r8
    mov     r1, r9
    GF32_MUL_FLAT_INLINE
    eors    r11, r11, r0

    movs    r1, #0
    movs    r0, #0
    movs    r5, #0
    movs    r2, #0
    movs    r3, #0
    mov     r12, r0

    @ Call 4: t11 = a1 * b1 -> r11 = ((r ^ t01) ^ t10) ^ t11 = c1
    mov     r0, r8
    mov     r1, r10
    GF32_MUL_FLAT_INLINE
    eors    r11, r11, r0

    ldr     r1, [sp, #44]
    str     r11, [r1]

    @ Scrub caller-saved temporaries before return
    movs    r0, #0
    movs    r1, #0
    movs    r2, #0
    movs    r3, #0
    movs    r5, #0
    movs    r7, #0
    mov     r12, r0
    pop     {r4-r11, pc}
.size sdith_gf2p32_sni_mul_2share_armv7m, .-sdith_gf2p32_sni_mul_2share_armv7m





.global sdith_gf2p32_rni_online_armv7m
.type sdith_gf2p32_rni_online_armv7m, %function
sdith_gf2p32_rni_online_armv7m:
    push    {r4-r11, lr}
    mov     r4, r0
    ldr     r8, [r4, #0]
    eors    r8, r8, r1
    ldr     r9, [r4, #4]
    eors    r9, r9, r2

    mov     r0, r8
    mov     r1, r9
    GF32_MUL_FLAT_INLINE
    mov     r10, r0

    /* Load t_mul[2] first so the mask term protects intermediate accumulations
     * before folding in a1*r2 and b1*r1. */
    mov     r0, r8
    ldr     r1, [r4, #24]
    GF32_MUL_FLAT_INLINE
    ldr     r11, [r4, #8]
    eors    r11, r11, r0

    mov     r0, r9
    ldr     r1, [r4, #20]
    GF32_MUL_FLAT_INLINE
    eors    r11, r11, r0

    movs    r0, #0
    mov     r0, r11
    ldr     r1, [r4, #16]
    GF32_MUL_FLAT_INLINE
    eors    r0, r0, r10
    ldr     r1, [r4, #12]
    eors    r0, r0, r1
    movs    r1, #0
    movs    r2, #0
    movs    r3, #0
    movs    r5, #0
    movs    r7, #0
    mov     r12, r1

    pop     {r4-r11, pc}
.size sdith_gf2p32_rni_online_armv7m, .-sdith_gf2p32_rni_online_armv7m

#endif
