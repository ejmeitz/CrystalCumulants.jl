# Peak process memory

Whole-process high-water mark including loading, compilation, any reference checks, warmup and both kernels. Not a separate peak for F1 or F2. Not virtual address-space size.

| Material | Primitive atoms | Peak resident memory (GB) |
|---|---:|---:|
| LJ_Ar_primitive | 1 | 1.989 |
| LJ_Ne_primitive | 1 | 2.056 |
| beta_Zr | 1 | 2.043 |
| BeTe | 2 | 2.063 |
| MgO | 2 | 2.053 |
| SW_Si_primitive | 2 | 2.080 |
| CaF2 | 3 | 2.075 |
| GaN_wurtzite | 4 | 2.127 |
| LiCoO2 | 4 | 2.116 |
| LiYS2 | 4 | 2.087 |
| Li4NCl | 6 | 2.162 |
| Cu3VSe4 | 8 | 2.322 |
| CuAlSe2 | 8 | 2.327 |
| SnSe | 8 | 2.465 |
| Rb2AlTlH6 | 10 | 2.776 |
| MgAl2O4 | 14 | 4.534 |
| Ca2NH | 16 | 6.173 |
| CuSbS2 | 16 | 6.151 |

Julia allocated_bytes is cumulative allocation traffic during each timed call, not peak resident or live memory.
