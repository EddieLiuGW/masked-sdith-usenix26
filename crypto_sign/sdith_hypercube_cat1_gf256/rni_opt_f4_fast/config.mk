# RNI (Common Shares) + opt + selective masked Keccak, profile-9 style.
# This package selects the fast all-ARM SNI Keccak backend on Cortex-M4/L4:
#   KeccakP1600_*     -> ARMv7-M 32-bit bit-interleaved provider
#   KeccakP1600MPC_*  -> ARMv7-M masked MPC provider
#
# Override with SDITH_KECCAK_BACKEND=ind|dom|sni for comparison builds.
SDITH_KECCAK_BACKEND ?= sni
ifeq ($(SDITH_KECCAK_BACKEND),ind)
SDITH_KECCAK_BACKEND_DEF = -DSDITH_KECCAK_IND_SECURE
else ifeq ($(SDITH_KECCAK_BACKEND),dom)
SDITH_KECCAK_BACKEND_DEF = -DSDITH_KECCAK_DOM_SECURE
else ifeq ($(SDITH_KECCAK_BACKEND),sni)
SDITH_KECCAK_BACKEND_DEF = -DSDITH_KECCAK_SNI_SECURE
else
$(error SDITH_KECCAK_BACKEND must be one of ind, dom, sni)
endif

RNI_OPT_DEFS = -DSDITH_PROFILE=9 -DSDITH_USE_MASKED_SK -DSDITH_USE_COMMONSHARES -DSDITH_KECCAK_SELECTIVE $(SDITH_KECCAK_BACKEND_DEF) -DMASKING_T=2 -DSDITH_CS_USE_ARMV7M_GF2P32
CFLAGS += $(RNI_OPT_DEFS) -DNDEBUG
HOST_CFLAGS += $(RNI_OPT_DEFS) -DNDEBUG
CPPFLAGS += -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/commonshares_component -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/commonshares_component/include -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/sha3_mpc -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/sha3
HOST_CPPFLAGS += -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/commonshares_component -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/commonshares_component/include -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/sha3_mpc -Icrypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast/sha3

bin/crypto_sign_sdith_hypercube_cat1_gf256_rni_opt_f4_fast_%.bin: elf/crypto_sign_sdith_hypercube_cat1_gf256_rni_opt_f4_fast_%.elf
	@echo "  OBJCOPY $@"
	$(Q)[ -d $(@D) ] || mkdir -p $(@D)
	$(Q)$(OBJCOPY) -Obinary -R .ram2 -R .ccm $< $@
