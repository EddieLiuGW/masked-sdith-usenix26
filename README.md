# Masked SDitH-Hypercube Implementation

Official implementation for the **USENIX Security 2026** paper:

> **Amortizing Randomness Cost: Efficient Masked Implementation of SDitH Signatures with Common Shares**  
> Guowei Liu, Weijia Wang, Lixuan Wu, Chaoran Wang, Yanhong Fan, Jinliang Wang, and Meiqin Wang  
> *35th USENIX Security Symposium (USENIX Security 2026)*, pp. 517–531  
> Paper: https://www.usenix.org/conference/usenixsecurity26/presentation/liu-guowei  
> Zenodo: https://doi.org/10.5281/zenodo.20432039

This repository hosts the maintained `v1.1` implementation along with updated STM32F407 evaluation results. Future updates will be maintained here.

---

## Implementations

All implementations target `sdith_hypercube_cat1_gf256` (`CRYPTO_VERSION = "1.01"`) under PQM4:

| Implementation directory | Description |
| :--- | :--- |
| `ref_f4_fast` | Unmasked reference SDitH-Hypercube Cat.1 GF(256) implementation |
| `sni_noopt_f4_fast` | SNI/ISW masked implementation without Sec/Pub optimization |
| `sni_opt_f4_fast` | SNI/ISW masked implementation with Sec/Pub optimization and selective masked Keccak |
| `rni_noopt_f4_fast` | RNI / Common Shares masked implementation without Sec/Pub optimization |
| `rni_opt_f4_fast` | RNI / Common Shares masked implementation with Sec/Pub optimization |

---

## Build (PQM4 / STM32F407DISCOVERY)

Place `crypto_sign/` at the root of a standard [PQM4](https://github.com/mupq/pqm4) checkout (requires `arm-none-eabi-gcc`, `mupq`, and `libopencm3`):

```sh
# Build all PQM4 binaries for one implementation
make -j4 PLATFORM=stm32f4discovery \
  IMPLEMENTATION_PATH=crypto_sign/sdith_hypercube_cat1_gf256/<implementation>

# Select masked Keccak backend: ind, dom, or sni (default: sni)
make -j4 PLATFORM=stm32f4discovery \
  SDITH_KECCAK_BACKEND=sni \
  IMPLEMENTATION_PATH=crypto_sign/sdith_hypercube_cat1_gf256/rni_opt_f4_fast
```

---

## Updated Evaluation Results (STM32F407DISCOVERY)

Numbers highlighted in $\textcolor{red}{\text{red}}$ indicate updated values relative to the published paper. Briefly, these updates reflect three implementation refinements under our first-order ($t = 1$) protection model:

- **Symmetric First-Order Key Refresh (`300 B/sig`)**: Because this implementation targets first-order masking, all four masked arithmetic profiles use a single per-signature Boolean refresh of the secret-key shares (`300 B/sig`), updating the `Refresh` column in Table 1 while keeping the arithmetic masking randomness (`FillN` and `MPCsec`) separated and unchanged.
- **Direct Masked-XOF Sharing in `Com_N`**: Last-party completion reuses independent masked-XOF shares directly before `Com_N` with `0 B` additional randomness, removing redundant `GF(2^32)` packing multiplications (`RNI+opt` becomes slightly faster than `SNI+opt`).
- **Updated STM32F407 Measurements**: Static workspace allocation and ARMv7-M assembly refinements update the end-to-end `24 MHz` signing cycles and memory footprints in Table 2.

### Table 1: Online Fresh Masking Randomness per Signature at L1

| Arithmetic profile | Keccak backend | `XOF+Com_N` (KiB) | `FillN` (B) | `MPCsec` (B) | `Refresh` (B) | Online Total (KiB) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `SNI` | `IND` | 0 | 204 | 3,264 | $\textcolor{red}{300}$ | $\textcolor{red}{3.68}$ |
| `SNI` | `DOM` | 41,118.75 | 204 | 3,264 | $\textcolor{red}{300}$ | $\textcolor{red}{41,122.43}$ |
| `SNI` | `SNI` | 82,237.50 | 204 | 3,264 | $\textcolor{red}{300}$ | $\textcolor{red}{82,241.18}$ |
| `SNI+opt` | `IND` | 0 | 204 | 0 | $\textcolor{red}{300}$ | $\textcolor{red}{0.49}$ |
| `SNI+opt` | `DOM` | 41,118.75 | 204 | 0 | $\textcolor{red}{300}$ | $\textcolor{red}{41,119.24}$ |
| `SNI+opt` | `SNI` | 82,237.50 | 204 | 0 | $\textcolor{red}{300}$ | $\textcolor{red}{82,237.99}$ |
| `RNI / RNI+opt` | `IND` | 0 | 16 | 0 | $\textcolor{red}{300}$ | $\textcolor{red}{0.309}$ |
| `RNI / RNI+opt` | `DOM` | 41,118.75 | 16 | 0 | $\textcolor{red}{300}$ | $\textcolor{red}{41,119.06}$ |
| `RNI / RNI+opt` | `SNI` | 82,237.50 | 16 | 0 | $\textcolor{red}{300}$ | $\textcolor{red}{82,237.81}$ |

*Note: All four masked arithmetic profiles use symmetric once-per-signature secret-key refresh (`300 B/sig`). Initial Keccak state re-sharing remains `69,904 B/sig` across `IND`, `DOM`, and `SNI`.*

### Table 2: End-to-End Signing Cost and Footprint on STM32F407VGT6

Measured on `STM32F407VGT6` at `24 MHz` (`arm-none-eabi-gcc 13.2.1 -O3`). Footprint values are reported as `Flash / Static-RAM / Signing-Stack` in `KiB`.

| Keccak setting | Metric | `SNI` | `SNI+opt` | `RNI` | `RNI+opt` |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `IND` | Cycles (Mcyc) | $\textcolor{red}{969.8\ [1.94\times]}$ | $\textcolor{red}{967.7\ [1.94\times]}$ | $\textcolor{red}{981.3\ [1.97\times]}$ | $\textcolor{red}{965.2\ [1.93\times]}$ |
| `IND` | Footprint (KiB) | $\textcolor{red}{84.2\ /\ 145.8\ /\ 32.86}$ | $\textcolor{red}{84.0\ /\ 145.8\ /\ 32.86}$ | $\textcolor{red}{87.0\ /\ 145.8\ /\ 32.91}$ | $\textcolor{red}{84.7\ /\ 147.4\ /\ 32.88}$ |
| `DOM` | Cycles (Mcyc) | $\textcolor{red}{1,265.9\ [2.54\times]}$ | $\textcolor{red}{1,263.8\ [2.53\times]}$ | $\textcolor{red}{1,277.3\ [2.56\times]}$ | $\textcolor{red}{1,261.2\ [2.53\times]}$ |
| `DOM` | Footprint (KiB) | $\textcolor{red}{92.6\ /\ 145.8\ /\ 32.88}$ | $\textcolor{red}{92.4\ /\ 145.8\ /\ 32.88}$ | $\textcolor{red}{95.4\ /\ 145.8\ /\ 32.93}$ | $\textcolor{red}{93.1\ /\ 147.4\ /\ 32.90}$ |
| `SNI` | Cycles (Mcyc) | $\textcolor{red}{1,551.2\ [3.11\times]}$ | $\textcolor{red}{1,549.1\ [3.11\times]}$ | $\textcolor{red}{1,562.7\ [3.13\times]}$ | $\textcolor{red}{1,546.6\ [3.10\times]}$ |
| `SNI` | Footprint (KiB) | $\textcolor{red}{100.3\ /\ 145.8\ /\ 32.93}$ | $\textcolor{red}{100.0\ /\ 145.8\ /\ 32.93}$ | $\textcolor{red}{103.0\ /\ 145.8\ /\ 32.95}$ | $\textcolor{red}{100.8\ /\ 147.4\ /\ 32.92}$ |
| `Unprotected baseline` | Cycles (Mcyc) | $\textcolor{red}{498.9\ [1.00\times]}$ | — | — | — |
| `Unprotected baseline` | Footprint (KiB) | $\textcolor{red}{24.8\ /\ 117.6\ /\ 1.61}$ | — | — | — |

---

## Side-Channel Evaluation (EM TVLA)

First-order fixed-vs-random Welch $t$-test evaluated on `STM32F407VGT6 @ 24 MHz` using a near-field EM probe and `PicoScope 6424E` (`10-bit`, `312.5 MS/s`, `1,000,000` traces per kernel).

### Masked Arithmetic and Linear Kernels (`1,000,000` Traces)

![EM TVLA for Masked Arithmetic and Linear Kernels (1M Traces)](figures/em_tvla_arithmetic_1m.png)

### Masked Keccak and Leaf Commitment (`1,000,000` Traces)

![EM TVLA for Masked Keccak and Com_N (1M Traces)](figures/em_tvla_keccak_comn_1m.png)

| Kernel | Traces | Samples | Threshold ($\alpha = 10^{-3}$) | Max $\lvert t \rvert$ |
| :--- | ---: | ---: | ---: | ---: |
| `RNI Mul` | 1,000,000 | 65,958 | 5.66 | $\textcolor{red}{4.02}$ |
| `SNI Mul` | 1,000,000 | 66,739 | 5.66 | $\textcolor{red}{4.51}$ |
| `SNI-Keccak` | 1,000,000 | 234,918 | 5.87 | $\textcolor{red}{5.03}$ |
| `Com_N` | 1,000,000 | 234,918 | 5.87 | $\textcolor{red}{4.54}$ |
| `TrivAff` | 1,000,000 | 196,054 | 5.84 | $\textcolor{red}{4.34}$ |

---

## Citation

```bibtex
@inproceedings{liu2026sdith,
  author    = {Guowei Liu and Weijia Wang and Lixuan Wu and Chaoran Wang and Yanhong Fan and Jinliang Wang and Meiqin Wang},
  title     = {Amortizing Randomness Cost: Efficient Masked Implementation of {SDitH} Signatures with Common Shares},
  booktitle = {35th USENIX Security Symposium (USENIX Security 26)},
  year      = {2026},
  month     = aug,
  address   = {Baltimore, MD},
  pages     = {517--531},
  isbn      = {978-1-939133-58-8},
  publisher = {USENIX Association},
  url       = {https://www.usenix.org/conference/usenixsecurity26/presentation/liu-guowei}
}
```

---

## License

This project is released under the [MIT License](LICENSE).
