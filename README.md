# Liquidity-Coupled Local Stochastic Volatility PDE Solver

## Liquidity-dependent option pricing

C++20 European-option pricing on nonuniform grids with Rannacher smoothing and Craig–Sneyd ADI.

## Three approximation layers in a pricing computation

The liquidity map determines the coefficient model. Finite differences and ADI approximate its PDE. Local interpolation then recovers point values and Greeks. These are distinct error sources and need distinct references.

```mermaid
flowchart LR
 A[Parameters and liquidity surface] --> B[Anchored nonuniform grids]
 B --> C[Prepared coefficients and workspaces]
 C --> D[Rannacher startup]
 D --> E[Craig-Sneyd ADI evolution]
 E --> F[Boundary treatment and diagnostics]
 F --> G[Price / delta / gamma interpolation]
```

## The two-factor pricing equation

In time to maturity $\tau=T-t$, $\partial_\tau C=(A_0+A_1+A_2)C$. The spot operator contains $\frac12\sigma_{loc}^2vS^2C_{SS}+rSC_S-rC/2$; the variance operator contains $\frac12\xi^2vC_{vv}+\kappa(\bar v-v)C_v-rC/2$; the mixed term is $\rho\xi\sigma_{loc}vS C_{Sv}$. The liquidity coupling is $\sigma_{loc}=\mathrm{clamp}(\sigma_0/(\epsilon+\max(0,I_{LOB})),\sigma_{min},\sigma_{max})$, where $I_{LOB}$ integrates density over a bounded price window. This modeling assumption requires calibration. Preparation samples the immutable surface and allocates workspaces before the time loop. Limiting cases and refinement tests assess discretization error separately from liquidity-model misspecification.

## Grids, surfaces and solver components

src/, include/klsv/, tests/, benchmarks/, examples/

[Detailed technical notes](docs/TECHNICAL_NOTES.md) document the implementation and model boundaries.

## Numerical design decisions

| Choice | Intended benefit | Error or diagnostic to inspect |
| --- | --- | --- |
| Sinh grids anchored at strike and initial variance | Concentrate nodes around payoff and evaluation geometry | Domain truncation and local resolution |
| Rannacher startup | Smooth the nonsmooth call payoff | Startup and time-step error |
| Craig–Sneyd ADI | Directional implicit solves with mixed-term correction | Splitting and explicit mixed-term error |
| Centered/upwind row selection | Preserve admissible spatial operator coefficients | Numerical diffusion where upwinding activates |
| Prepared liquidity tables | Move sampling and quadrature ahead of the time loop | Surface interpolation and quadrature error |
| Local point interpolation | Recover price and Greeks from grid values | Local mesh and Greek sensitivity |

The allocation diagnostic counts aligned allocations within the time loop. Preparation, returned results and external runtimes have separate allocation behavior. The mixed correction and nonuniform boundary rows also mean that an admissible one-dimensional stencil alone cannot certify positivity of every two-dimensional value.

## Implied-volatility sensitivity to the liquidity model

The demo holds its stochastic-variance specification fixed and replaces zero book density with a prescribed Gaussian surface. Call prices are inverted into Black–Scholes implied volatility at five strikes. This experiment examines sensitivity to the selected coefficient model.

![Model-generated implied-volatility curves and their shifts across five strikes](docs/figures/liquidity-model-iv-sensitivity.svg)

| Strike | Zero-density IV | Gaussian IV | Shift (bp) |
| --- | ---: | ---: | ---: |
| 80 | 22.694% | 17.817% | -487.69 |
| 90 | 21.074% | 15.490% | -558.40 |
| 100 | 19.556% | 13.617% | -593.97 |
| 110 | 18.164% | 12.386% | -577.86 |
| 120 | 16.949% | 11.818% | -513.17 |

The imposed surface produces shifts of roughly **−488 to −594 bp**. Such a large response makes calibration and misspecification analysis consequential. These are outputs of the selected model surfaces. An empirical comparison would additionally require observed option prices and an agreed calibration procedure.

The Gaussian demo reports a minimum grid value of **−0.00001899**. That value deserves explicit attention when interpreting positivity or extracting quantities near boundaries. The constant-variance analytic-reference experiment has a distinct configuration and error interpretation. [Demo output](docs/evidence/implied_volatility_demo.log).

## Performance & Quantitative Results

**Measurement protocol.** Apple M2, macOS 15.7.3, AppleClang 17, C++20 Release unless stated otherwise. The retained local runs had no CPU pinning or frequency control. The reference case uses a one-year European call with spot and strike 100, rate 3%, constant volatility 20% and zero book density. Each grid is solved once after preparation. Absolute Greek errors use the analytic call's delta and gamma.

| Grid | Call price | Relative price error | Absolute delta error | Absolute gamma error | Kernel (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 60×30×30 | 9.40493657 | 0.089944% | 4.09e-06 | 1.10e-05 | 9.01 |
| 100×40×50 | 9.41039155 | 0.031995% | 1.22e-06 | 3.86e-06 | 18.44 |
| 140×60×80 | 9.41191243 | 0.015839% | 1.04e-06 | 2.17e-06 | 40.64 |
| 200×100×100 | 9.41265687 | 0.007930% | 3.36e-07 | 9.50e-07 | 86.68 |

![The Black–Scholes price error falls as the grid is refined, while the measured PDE kernel time rises](docs/figures/pde-refinement.svg)

### Interpretation

The analytic price is **9.41340338**. Refining all three grid dimensions lowered the price error by **11.3×** across the measured grids. The finest result meets the existing relative price tolerance of **0.01%**. The simultaneous changes in spot grid, variance grid and time step do not identify a separate convergence order. All four solves reported zero aligned allocations in the time loop, the specific allocation class counted by this diagnostic.

### Distinct workload and model limits

The Gaussian-liquidity benchmark at 200×100×100 uses stochastic variance. Its five measured solves gave a median of **89.82 ms** and a model price of **6.954679**. The Black–Scholes oracle applies to the constant-volatility limit only. Qualifying the liquidity coupling would require a separately calibrated reference or empirical experiment. **43 numerical and functional tests** passed in the documented host configuration. [Refinement CSV](docs/evidence/refinement.csv) · [Experiment source](docs/evidence/refinement.cpp) · [Gaussian benchmark](docs/BENCHMARK.log).

### Reproduce the refinement experiment

After the serial Release build, run these commands from this project directory.

~~~sh
c++ -O3 -std=c++20 -I include docs/evidence/refinement.cpp build/libklsv_pde.a -o build/readme_refinement
./build/readme_refinement
~~~

## Build & Usage

CMake 3.21+, C++20. GoogleTest 1.14 is bundled for the full suite. OpenMP, AVX2 and Doxygen are optional.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DKLSV_BUILD_TESTS=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
./build/klsv_demo
```

The [local validation record](docs/LOCAL_VALIDATION.md) gives the tested configuration and the scope of its checks.


Benchmark used for the reported measurement:

```sh
./build/klsv_benchmark
```

The optional profiles were qualified on the documented host; see [configuration results](docs/OPTIONAL_CONFIGURATIONS.md). Non-host SIMD was rejected explicitly, not benchmarked.

## Related Work & Documentation

- [Technical notes](docs/TECHNICAL_NOTES.md).
- Companion project: [kinetic-lob-engine](https://github.com/TARCHIATO/kinetic-lob-engine).
- [Numerical Accuracy and Model Misspecification in Optimal Execution](docs/NUMERICAL_ACCURACY_AND_MODEL_MISSPECIFICATION.md).
